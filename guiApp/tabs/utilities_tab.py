"""
ExPfact Suite GUI - Utilities Tab

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the user interface for the 'Utilities' tab. This tab is a
    container for various helper scripts and analysis tools, organized into
    a nested QTabWidget. Tools include DynamX file processing,
    cross-validation, descriptive statistics, clustering, and dataset
    generation.

Inputs:
    User-selected input files and per-tool parameters entered in the nested
    sub-tabs' forms.

Outputs:
    Launches the corresponding python/ helper scripts as subprocesses via
    the main window's _run_script().
"""
import os
import sys
from pathlib import Path
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLabel, QLineEdit,
    QPushButton, QSpinBox, QDoubleSpinBox, QComboBox,
    QMessageBox, QGroupBox, QRadioButton, QTabWidget, QButtonGroup, QCheckBox,
    QScrollArea, QFileDialog
)

class UtilitiesTab(QWidget):
    """
    A QWidget that contains a QTabWidget for various utility functions.
    """
    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self._setup_ui()

    @staticmethod
    def _make_scrollable(content: QWidget) -> QWidget:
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
        util_tab_widget = QTabWidget(self)

        util_tab_widget.addTab(self._make_scrollable(self._create_dnyx_tab()), "Process DynamX")
        util_tab_widget.addTab(self._make_scrollable(self._create_cv_tab()), "Cross Validation")
        util_tab_widget.addTab(self._make_scrollable(self._create_desc_stats_tab()), "Descriptive Statistics")
        util_tab_widget.addTab(self._make_scrollable(self._create_clustering_tab()), "Clustering")
        util_tab_widget.addTab(self._make_scrollable(self._create_generate_tab()), "Generate Dataset")
        util_tab_widget.addTab(self._make_scrollable(self._create_hxms_conversion_tab()), "HXMS Conversion")

        main_layout.addWidget(util_tab_widget)

    # --- Public Methods for Cross-Tab Communication ---
    def update_desc_stats_prefix(self, text):
        """Slot to update the results prefix in the Descriptive Statistics tab."""
        if hasattr(self, 'desc_stats_res_edit'):
            self.desc_stats_res_edit.setText(text)

    # --- Sub-Tab Creation Methods ---
    def _create_dnyx_tab(self):
        """Create the Process DynamX tab with nested sub-tabs."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        # Create nested tab widget for DynamX processing options
        dynamx_tab_widget = QTabWidget(tab)
        dynamx_tab_widget.addTab(self._make_scrollable(self._create_cluster_to_expfact_tab()), "Cluster to ExPfact")
        dynamx_tab_widget.addTab(self._make_scrollable(self._create_state_to_expfact_tab()), "State to ExPfact")
        dynamx_tab_widget.addTab(self._make_scrollable(self._create_cluster_to_state_tab()), "Cluster to State")

        layout.addWidget(dynamx_tab_widget)
        return tab

    def _create_cluster_to_expfact_tab(self):
        """Create the Cluster to ExPfact conversion sub-tab."""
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
        self.dnyx_norm_method_combo.addItems(["1: Theoretical MaxUptake", "2: Fully Deuterated Sample", "3: No Normalization"])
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

        # --- Mode toggle ---
        mode_widget = QWidget()
        mode_layout = QHBoxLayout(mode_widget)
        mode_layout.setContentsMargins(0, 0, 0, 0)
        self.cv_dynamix_mode_radio = QRadioButton("DynamX CSV")
        self.cv_legacy_mode_radio = QRadioButton("Legacy (.dexp + .ass)")
        self.cv_dynamix_mode_radio.setChecked(True)
        mode_layout.addWidget(self.cv_dynamix_mode_radio)
        mode_layout.addWidget(self.cv_legacy_mode_radio)
        mode_layout.addStretch()
        form.addRow("Input Mode:", mode_widget)

        # --- Legacy panel ---
        self._cv_legacy_input_panel = QWidget()
        legacy_form = QFormLayout(self._cv_legacy_input_panel)
        legacy_form.setContentsMargins(0, 0, 0, 0)

        self.cv_dexp_edit = QLineEdit()
        hb_cv_dexp = QHBoxLayout()
        hb_cv_dexp.setContentsMargins(0, 0, 0, 0)
        hb_cv_dexp.addWidget(self.cv_dexp_edit)
        hb_cv_dexp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.cv_dexp_edit, "Dexp File")))
        legacy_form.addRow("Dexp File (--dexp):", hb_cv_dexp)

        self.cv_ass_edit = QLineEdit()
        hb_cv_ass = QHBoxLayout()
        hb_cv_ass.setContentsMargins(0, 0, 0, 0)
        hb_cv_ass.addWidget(self.cv_ass_edit)
        hb_cv_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.cv_ass_edit, "Assignments File")))
        legacy_form.addRow("Assignments File (--ass):", hb_cv_ass)

        form.addRow(self._cv_legacy_input_panel)
        self._cv_legacy_input_panel.setVisible(False)

        # --- DynamX panel ---
        self._cv_dynamix_input_panel = QWidget()
        dyn_form = QFormLayout(self._cv_dynamix_input_panel)
        dyn_form.setContentsMargins(0, 0, 0, 0)

        self.cv_dynamix_csv_edit = QLineEdit()
        hb_cv_csv = QHBoxLayout()
        hb_cv_csv.setContentsMargins(0, 0, 0, 0)
        hb_cv_csv.addWidget(self.cv_dynamix_csv_edit)
        browse_cv_csv_btn = QPushButton("Browse...")
        browse_cv_csv_btn.clicked.connect(self._browse_cv_dynamix_file)
        hb_cv_csv.addWidget(browse_cv_csv_btn)
        dyn_form.addRow("DynamX CSV (--dynamix):", hb_cv_csv)

        self.cv_dynamix_format_combo = QComboBox()
        self.cv_dynamix_format_combo.addItems(["Cluster", "State"])
        self.cv_dynamix_format_combo.setToolTip(
            "Cluster: raw per-charge-state data (Center/z/MHP columns).\n"
            "State: already-aggregated data with a plain Uptake column."
        )
        dyn_form.addRow("Format (--dynamix_format):", self.cv_dynamix_format_combo)

        self.cv_dynamix_state_combo = QComboBox()
        self.cv_dynamix_state_combo.setMinimumWidth(200)
        self.cv_dynamix_state_combo.setToolTip("Experimental condition to fit. Populated automatically when a CSV file is loaded.")
        dyn_form.addRow("Experimental State (--state):", self.cv_dynamix_state_combo)

        self.cv_dynamix_norm_combo = QComboBox()
        self.cv_dynamix_norm_combo.addItems([
            "1 – Theoretical MaxUptake × D2O%",
            "2 – Fully Deuterated Reference",
            "3 – No Normalization (raw Da)",
        ])
        self.cv_dynamix_norm_combo.currentIndexChanged.connect(self._on_cv_dynamix_norm_changed)
        dyn_form.addRow("Normalization (--norm_method):", self.cv_dynamix_norm_combo)

        self._cv_dynamix_d2o_widget = QWidget()
        d2o_layout = QHBoxLayout(self._cv_dynamix_d2o_widget)
        d2o_layout.setContentsMargins(0, 0, 0, 0)
        self.cv_dynamix_d2o_spin = QDoubleSpinBox()
        self.cv_dynamix_d2o_spin.setRange(0.0, 100.0)
        self.cv_dynamix_d2o_spin.setValue(90.0)
        self.cv_dynamix_d2o_spin.setDecimals(1)
        self.cv_dynamix_d2o_spin.setSuffix(" %")
        d2o_layout.addWidget(self.cv_dynamix_d2o_spin)
        d2o_layout.addStretch()
        dyn_form.addRow("D2O% (--d2o_perc):", self._cv_dynamix_d2o_widget)

        self.cv_dynamix_time_unit_combo = QComboBox()
        self.cv_dynamix_time_unit_combo.addItems(["min", "sec", "hr"])
        dyn_form.addRow("Input Time Unit:", self.cv_dynamix_time_unit_combo)

        form.addRow(self._cv_dynamix_input_panel)

        # Connect mode toggle
        self.cv_legacy_mode_radio.toggled.connect(self._cv_toggle_input_mode)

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
        self.cv_ph_spin.setToolTip(
            "Used as-is -- no D2O/pD correction applied internally. "
            "If your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), "
            "apply it before entering this value."
        )
        form.addRow("pH (--pH):", self.cv_ph_spin)

        layout.addLayout(form)
        run_button = QPushButton("Run Cross Validation")
        run_button.setObjectName("run_button_cv")
        run_button.clicked.connect(self._run_cross_validation)
        layout.addWidget(run_button)
        layout.addStretch()
        return tab

    def _cv_toggle_input_mode(self, legacy_checked: bool) -> None:
        """Show legacy or DynamX input panel based on mode selection."""
        self._cv_legacy_input_panel.setVisible(legacy_checked)
        self._cv_dynamix_input_panel.setVisible(not legacy_checked)

    def _on_cv_dynamix_norm_changed(self, idx: int) -> None:
        """Show D2O% field only when normalization method 1 is selected."""
        self._cv_dynamix_d2o_widget.setVisible(idx == 0)

    def _ensure_python_dir_on_path(self) -> None:
        python_dir = Path(__file__).parent.parent.parent / "python"
        if str(python_dir) not in sys.path:
            sys.path.insert(0, str(python_dir))

    def _browse_cv_dynamix_file(self) -> None:
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select DynamX CSV", "",
            "CSV Files (*.csv);;All Files (*)",
        )
        if not file_path:
            return
        self.cv_dynamix_csv_edit.setText(file_path)
        self._load_cv_dynamix_states(file_path)

    def _load_cv_dynamix_states(self, csv_path: str) -> None:
        """Populate the experimental state dropdown from a DynamX CSV file."""
        self._ensure_python_dir_on_path()
        try:
            from read import get_dynamix_states
            states = get_dynamix_states(csv_path)
            self.cv_dynamix_state_combo.clear()
            self.cv_dynamix_state_combo.addItems(states)
        except Exception as e:
            QMessageBox.warning(self, "Error Reading DynamX File", f"Could not read states:\n{e}")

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
        # Show warning if "No Normalization" is selected
        if self.dnyx_norm_method_combo.currentIndex() == 2:
            reply = QMessageBox.warning(
                self,
                "No Normalization Warning",
                "You have selected 'No Normalization'.\n\n"
                "Output values will be raw uptake in Daltons (not 0-1 scale).\n"
                "These values are NOT compatible with exPfact fitting.\n\n"
                "Do you want to continue?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No
            )
            if reply == QMessageBox.StandardButton.No:
                return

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

    def _create_cluster_to_state_tab(self):
        """Create the Cluster to State conversion sub-tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form = QFormLayout()

        # Input cluster file
        self.cluster_to_state_input_edit = QLineEdit()
        hb_input = QHBoxLayout()
        hb_input.addWidget(self.cluster_to_state_input_edit)
        hb_input.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.cluster_to_state_input_edit, "DynamX Cluster CSV File")))
        form.addRow("Input Cluster File (.csv):", hb_input)

        # Input time unit
        input_time_layout = QHBoxLayout()
        self.cluster_input_time_group = QButtonGroup(self)
        self.cluster_input_time_sec = QRadioButton("sec")
        self.cluster_input_time_min = QRadioButton("min")
        self.cluster_input_time_hr = QRadioButton("hr")
        self.cluster_input_time_group.addButton(self.cluster_input_time_sec)
        self.cluster_input_time_group.addButton(self.cluster_input_time_min)
        self.cluster_input_time_group.addButton(self.cluster_input_time_hr)
        self.cluster_input_time_min.setChecked(True)  # Default
        input_time_layout.addWidget(self.cluster_input_time_sec)
        input_time_layout.addWidget(self.cluster_input_time_min)
        input_time_layout.addWidget(self.cluster_input_time_hr)
        input_time_layout.addStretch()
        form.addRow("Input Time Unit (CSV):", input_time_layout)

        # Output time unit
        output_time_layout = QHBoxLayout()
        self.cluster_output_time_group = QButtonGroup(self)
        self.cluster_output_time_sec = QRadioButton("sec")
        self.cluster_output_time_min = QRadioButton("min")
        self.cluster_output_time_hr = QRadioButton("hr")
        self.cluster_output_time_group.addButton(self.cluster_output_time_sec)
        self.cluster_output_time_group.addButton(self.cluster_output_time_min)
        self.cluster_output_time_group.addButton(self.cluster_output_time_hr)
        self.cluster_output_time_min.setChecked(True)  # Default
        output_time_layout.addWidget(self.cluster_output_time_sec)
        output_time_layout.addWidget(self.cluster_output_time_min)
        output_time_layout.addWidget(self.cluster_output_time_hr)
        output_time_layout.addStretch()
        form.addRow("Output Time Unit (state):", output_time_layout)

        layout.addLayout(form)

        run_button = QPushButton("Convert to State Format")
        run_button.setObjectName("run_button_cluster_to_state")
        run_button.clicked.connect(self._run_cluster_to_state)
        layout.addWidget(run_button)
        layout.addStretch()

        return tab

    def _run_cluster_to_state(self):
        """Execute the cluster_to_state.py script."""
        input_file = self.cluster_to_state_input_edit.text()

        if not input_file:
            from PyQt6.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Missing Input", "Please select an input cluster CSV file.")
            return

        args = [input_file]

        # Get selected input time unit
        if self.cluster_input_time_sec.isChecked():
            input_time_unit = "sec"
        elif self.cluster_input_time_min.isChecked():
            input_time_unit = "min"
        else:
            input_time_unit = "hr"
        args.extend(["--input_time_unit", input_time_unit])

        # Get selected output time unit
        if self.cluster_output_time_sec.isChecked():
            output_time_unit = "sec"
        elif self.cluster_output_time_min.isChecked():
            output_time_unit = "min"
        else:
            output_time_unit = "hr"
        args.extend(["--output_time_unit", output_time_unit])

        self.main_window._run_script("cluster_to_state.py", args)

    def _create_state_to_expfact_tab(self):
        """Create the State to ExPfact conversion sub-tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form = QFormLayout()

        # Input state file
        self.state_to_expfact_input_edit = QLineEdit()
        hb_input = QHBoxLayout()
        hb_input.addWidget(self.state_to_expfact_input_edit)
        hb_input.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.state_to_expfact_input_edit, "DynamX State CSV File")))
        form.addRow("Input State File (.csv):", hb_input)

        # Input time unit
        input_time_layout = QHBoxLayout()
        self.state_input_time_group = QButtonGroup(self)
        self.state_input_time_sec = QRadioButton("sec")
        self.state_input_time_min = QRadioButton("min")
        self.state_input_time_hr = QRadioButton("hr")
        self.state_input_time_group.addButton(self.state_input_time_sec)
        self.state_input_time_group.addButton(self.state_input_time_min)
        self.state_input_time_group.addButton(self.state_input_time_hr)
        self.state_input_time_min.setChecked(True)  # Default
        input_time_layout.addWidget(self.state_input_time_sec)
        input_time_layout.addWidget(self.state_input_time_min)
        input_time_layout.addWidget(self.state_input_time_hr)
        input_time_layout.addStretch()
        form.addRow("Input Time Unit (CSV):", input_time_layout)

        # Output time unit
        output_time_layout = QHBoxLayout()
        self.state_output_time_group = QButtonGroup(self)
        self.state_output_time_sec = QRadioButton("sec")
        self.state_output_time_min = QRadioButton("min")
        self.state_output_time_hr = QRadioButton("hr")
        self.state_output_time_group.addButton(self.state_output_time_sec)
        self.state_output_time_group.addButton(self.state_output_time_min)
        self.state_output_time_group.addButton(self.state_output_time_hr)
        self.state_output_time_hr.setChecked(True)  # Default
        output_time_layout.addWidget(self.state_output_time_sec)
        output_time_layout.addWidget(self.state_output_time_min)
        output_time_layout.addWidget(self.state_output_time_hr)
        output_time_layout.addStretch()
        form.addRow("Output Time Unit (.dexp):", output_time_layout)

        # Normalization method
        self.state_norm_method_combo = QComboBox()
        self.state_norm_method_combo.addItems(["1: Theoretical MaxUptake", "2: Empirical Maximum", "3: No Normalization"])
        form.addRow("Normalization Method:", self.state_norm_method_combo)

        # D2O percentage (only for method 1)
        self.state_d2o_perc_label = QLabel("D2O Percentage (0-100):")
        self.state_d2o_perc_spin = QSpinBox()
        self.state_d2o_perc_spin.setRange(0, 100)
        self.state_d2o_perc_spin.setValue(90)
        form.addRow(self.state_d2o_perc_label, self.state_d2o_perc_spin)
        self.state_norm_method_combo.currentIndexChanged.connect(
            lambda i: (self.state_d2o_perc_label.setVisible(i==0),
                      self.state_d2o_perc_spin.setVisible(i==0)))

        layout.addLayout(form)

        run_button = QPushButton("Convert to ExPfact Format")
        run_button.setObjectName("run_button_state_to_expfact")
        run_button.clicked.connect(self._run_state_to_expfact)
        layout.addWidget(run_button)
        layout.addStretch()

        return tab

    def _run_state_to_expfact(self):
        """Execute the state_to_expfact.py script."""
        input_file = self.state_to_expfact_input_edit.text()

        if not input_file:
            QMessageBox.warning(self, "Missing Input", "Please select an input state CSV file.")
            return

        # Show warning if "No Normalization" is selected
        if self.state_norm_method_combo.currentIndex() == 2:
            reply = QMessageBox.warning(
                self,
                "No Normalization Warning",
                "You have selected 'No Normalization'.\n\n"
                "Output values will be raw uptake in Daltons (not 0-1 scale).\n"
                "These values are NOT compatible with exPfact fitting.\n\n"
                "Do you want to continue?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No
            )
            if reply == QMessageBox.StandardButton.No:
                return

        args = [input_file, "--norm_method", self.state_norm_method_combo.currentText().split(':')[0]]

        # Add D2O percentage if method 1 is selected
        if self.state_norm_method_combo.currentIndex() == 0:
            args.extend(["--d2o_perc", str(self.state_d2o_perc_spin.value())])

        # Get selected input time unit
        if self.state_input_time_sec.isChecked():
            input_time_unit = "sec"
        elif self.state_input_time_min.isChecked():
            input_time_unit = "min"
        else:
            input_time_unit = "hr"
        args.extend(["--input_time_unit", input_time_unit])

        # Get selected output time unit
        if self.state_output_time_sec.isChecked():
            output_time_unit = "sec"
        elif self.state_output_time_min.isChecked():
            output_time_unit = "min"
        else:
            output_time_unit = "hr"
        args.extend(["--output_time_unit", output_time_unit])

        self.main_window._run_script("state_to_expfact.py", args)

    def _run_cross_validation(self):
        if self.cv_dynamix_mode_radio.isChecked():
            if not self.cv_dynamix_csv_edit.text().strip():
                QMessageBox.warning(self, "Input Error", "DynamX CSV file is required.")
                return
            norm_method = str(self.cv_dynamix_norm_combo.currentIndex() + 1)
            dynamix_format = self.cv_dynamix_format_combo.currentText().lower()
            args = [
                "--dynamix", self.cv_dynamix_csv_edit.text().strip(),
                "--dynamix_format", dynamix_format,
                "--norm_method", norm_method,
                "--input_time_unit", self.cv_dynamix_time_unit_combo.currentText(),
            ]
            selected_state = self.cv_dynamix_state_combo.currentText().strip()
            if selected_state:
                args.extend(["--state", selected_state])
            if norm_method == "1":
                args.extend(["--d2o_perc", str(self.cv_dynamix_d2o_spin.value())])
        else:
            if not all([self.cv_dexp_edit.text(), self.cv_ass_edit.text()]):
                QMessageBox.warning(self, "Input Error", "Dexp and Assignments files are required.")
                return
            args = ["--dexp", self.cv_dexp_edit.text(), "--ass", self.cv_ass_edit.text()]

        args.extend(["--seq", self.cv_seq_edit.text(), "--temp", str(self.cv_temp_spin.value()), "--pH", str(self.cv_ph_spin.value())])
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

    def _create_hxms_conversion_tab(self):
        """Create the HXMS conversion sub-tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        # Conversion direction selector
        direction_label = QLabel("Conversion Direction:")
        direction_label.setStyleSheet("font-weight: bold;")
        layout.addWidget(direction_label)

        direction_layout = QHBoxLayout()
        self.hxms_direction_group = QButtonGroup(self)
        self.hxms_expfact_to_hxms_radio = QRadioButton("ExPfact to HXMS")
        self.hxms_hxms_to_expfact_radio = QRadioButton("HXMS to ExPfact")
        self.hxms_hxms_to_expfact_radio.setChecked(True)  # Default
        self.hxms_direction_group.addButton(self.hxms_expfact_to_hxms_radio)
        self.hxms_direction_group.addButton(self.hxms_hxms_to_expfact_radio)
        direction_layout.addWidget(self.hxms_expfact_to_hxms_radio)
        direction_layout.addWidget(self.hxms_hxms_to_expfact_radio)
        direction_layout.addStretch()
        layout.addLayout(direction_layout)

        # --- ExPfact to HXMS Section ---
        self.expfact_to_hxms_widget = QWidget()
        expfact_to_hxms_layout = QVBoxLayout(self.expfact_to_hxms_widget)
        expfact_to_hxms_layout.setContentsMargins(0, 10, 0, 0)

        expfact_form = QFormLayout()

        # Required inputs
        self.hxms_ass_edit = QLineEdit()
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.hxms_ass_edit)
        hb_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.hxms_ass_edit, "Assignments File (.ass)")))
        expfact_form.addRow("Assignments File (.ass):", hb_ass)

        self.hxms_dexp_edit = QLineEdit()
        hb_dexp = QHBoxLayout()
        hb_dexp.addWidget(self.hxms_dexp_edit)
        hb_dexp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.hxms_dexp_edit, "Dexp File (.dexp)")))
        expfact_form.addRow("Dexp File (.dexp):", hb_dexp)

        self.hxms_seq_edit = QLineEdit()
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.hxms_seq_edit)
        hb_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.hxms_seq_edit, "Sequence File (.seq)")))
        expfact_form.addRow("Sequence File (.seq):", hb_seq)

        self.hxms_meta_edit = QLineEdit()
        hb_meta = QHBoxLayout()
        hb_meta.addWidget(self.hxms_meta_edit)
        hb_meta.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.hxms_meta_edit, "Metadata File")))
        expfact_form.addRow("Metadata File:", hb_meta)

        # Optional envelope file
        self.hxms_envelope_checkbox = QCheckBox("Include Envelope File")
        expfact_form.addRow(self.hxms_envelope_checkbox)

        self.hxms_envelope_edit = QLineEdit()
        self.hxms_envelope_edit.setEnabled(False)
        hb_envelope = QHBoxLayout()
        hb_envelope.addWidget(self.hxms_envelope_edit)
        self.hxms_envelope_browse_btn = QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.hxms_envelope_edit, "Envelope File (.envelope)"))
        self.hxms_envelope_browse_btn.setEnabled(False)
        hb_envelope.addWidget(self.hxms_envelope_browse_btn)
        expfact_form.addRow("Envelope File:", hb_envelope)

        self.hxms_envelope_checkbox.toggled.connect(self._toggle_envelope_input)

        # Options
        self.hxms_inf_token_edit = QLineEdit("inf")
        expfact_form.addRow("Inf Token:", self.hxms_inf_token_edit)

        self.hxms_time_format_combo = QComboBox()
        self.hxms_time_format_combo.addItems(["sci", "fixed"])
        expfact_form.addRow("Time Format:", self.hxms_time_format_combo)

        # Output
        self.hxms_output_edit = QLineEdit()
        self.hxms_output_edit.setPlaceholderText("Leave blank to auto-generate from .ass basename")
        hb_output = QHBoxLayout()
        hb_output.addWidget(self.hxms_output_edit)
        hb_output.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_save_file(self.hxms_output_edit, "Output HXMS File", "HXMS Files (*.hxms);;All Files (*)")))
        expfact_form.addRow("Output File (.hxms):", hb_output)

        expfact_to_hxms_layout.addLayout(expfact_form)
        layout.addWidget(self.expfact_to_hxms_widget)

        # --- HXMS to ExPfact Section ---
        self.hxms_to_expfact_widget = QWidget()
        hxms_to_expfact_layout = QVBoxLayout(self.hxms_to_expfact_widget)
        hxms_to_expfact_layout.setContentsMargins(0, 10, 0, 0)

        hxms_form = QFormLayout()

        # Input HXMS file
        self.expfact_hxms_edit = QLineEdit()
        hb_hxms = QHBoxLayout()
        hb_hxms.addWidget(self.expfact_hxms_edit)
        hb_hxms.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.expfact_hxms_edit, "HXMS File (.hxms)")))
        hxms_form.addRow("HXMS File (.hxms):", hb_hxms)

        # Output prefix
        self.expfact_output_prefix_edit = QLineEdit()
        self.expfact_output_prefix_edit.setPlaceholderText("Leave blank to use HXMS filename")
        hxms_form.addRow("Output Prefix:", self.expfact_output_prefix_edit)

        # Coverage threshold
        self.expfact_coverage_spin = QDoubleSpinBox()
        self.expfact_coverage_spin.setRange(0.00, 1.00)
        self.expfact_coverage_spin.setSingleStep(0.05)
        self.expfact_coverage_spin.setDecimals(2)
        self.expfact_coverage_spin.setValue(0.00)
        self.expfact_coverage_spin.setToolTip("Minimum fraction of peptide columns present to keep a time row (0.00 = no filtering)")
        hxms_form.addRow("Coverage Threshold:", self.expfact_coverage_spin)

        # Normalization method
        self.expfact_norm_method_combo = QComboBox()
        self.expfact_norm_method_combo.addItems(["theoretical", "empirical", "none"])
        self.expfact_norm_method_combo.setToolTip(
            "Theoretical: fractional = absolute / n_exchangeable\n"
            "Empirical: fractional = absolute / max_uptake_at_final_timepoint\n"
            "None: keep raw absolute deuteron uptake (Da), unnormalized"
        )
        hxms_form.addRow("Normalization Method:", self.expfact_norm_method_combo)

        hxms_to_expfact_layout.addLayout(hxms_form)
        layout.addWidget(self.hxms_to_expfact_widget)

        # Connect direction toggle
        self.hxms_expfact_to_hxms_radio.toggled.connect(self._toggle_hxms_direction)
        self._toggle_hxms_direction(False)  # Initial state (HXMS to ExPfact)

        # Convert button
        convert_button = QPushButton("Convert")
        convert_button.setObjectName("run_button_hxms_conversion")
        convert_button.clicked.connect(self._run_hxms_conversion)
        layout.addWidget(convert_button)

        layout.addStretch()
        return tab

    def _toggle_envelope_input(self, checked):
        """Enable/disable envelope file input."""
        self.hxms_envelope_edit.setEnabled(checked)
        self.hxms_envelope_browse_btn.setEnabled(checked)

    def _toggle_hxms_direction(self, expfact_to_hxms_selected):
        """Toggle between ExPfact→HXMS and HXMS→ExPfact sections."""
        self.expfact_to_hxms_widget.setVisible(expfact_to_hxms_selected)
        self.hxms_to_expfact_widget.setVisible(not expfact_to_hxms_selected)

    def _run_hxms_conversion(self):
        """Execute the appropriate HXMS conversion script based on direction."""
        if self.hxms_expfact_to_hxms_radio.isChecked():
            self._run_expfact_to_hxms()
        else:
            self._run_hxms_to_expfact()

    def _run_expfact_to_hxms(self):
        """Execute ExPfact_to_HXMS.py script."""
        # Validate required inputs
        ass_file = self.hxms_ass_edit.text()
        dexp_file = self.hxms_dexp_edit.text()
        seq_file = self.hxms_seq_edit.text()
        meta_file = self.hxms_meta_edit.text()

        if not ass_file or not dexp_file or not seq_file or not meta_file:
            QMessageBox.warning(self, "Missing Required Files",
                              "Please provide all required files:\n- Assignments (.ass)\n- Dexp (.dexp)\n- Sequence (.seq)\n- Metadata")
            return

        if not os.path.exists(ass_file):
            QMessageBox.warning(self, "File Not Found", f"Assignments file not found:\n{ass_file}")
            return
        if not os.path.exists(dexp_file):
            QMessageBox.warning(self, "File Not Found", f"Dexp file not found:\n{dexp_file}")
            return
        if not os.path.exists(seq_file):
            QMessageBox.warning(self, "File Not Found", f"Sequence file not found:\n{seq_file}")
            return
        if not os.path.exists(meta_file):
            QMessageBox.warning(self, "File Not Found", f"Metadata file not found:\n{meta_file}")
            return

        # Build arguments
        args = [
            "--ass", ass_file,
            "--dexp", dexp_file,
            "--seq", seq_file,
            "--meta", meta_file
        ]

        # Optional envelope
        if self.hxms_envelope_checkbox.isChecked() and self.hxms_envelope_edit.text():
            envelope_file = self.hxms_envelope_edit.text()
            if os.path.exists(envelope_file):
                args.extend(["--envelope", envelope_file])

        # Options
        args.extend(["--inf-token", self.hxms_inf_token_edit.text()])
        args.extend(["--time-format", self.hxms_time_format_combo.currentText()])

        # Output file
        if self.hxms_output_edit.text():
            args.extend(["-o", self.hxms_output_edit.text()])

        self.main_window._run_script("ExPfact_to_HXMS.py", args)

    def _run_hxms_to_expfact(self):
        """Execute HXMS_to_ExPfact.py script."""
        # Validate required input
        hxms_file = self.expfact_hxms_edit.text()

        if not hxms_file:
            QMessageBox.warning(self, "Missing Required File",
                              "Please provide the HXMS file (.hxms)")
            return

        if not os.path.exists(hxms_file):
            QMessageBox.warning(self, "File Not Found", f"HXMS file not found:\n{hxms_file}")
            return

        # Build arguments
        args = [hxms_file]

        # Output prefix
        output_prefix = self.expfact_output_prefix_edit.text()
        if output_prefix:
            args.append(output_prefix)
        else:
            # Use HXMS filename without extension as prefix
            basename = os.path.splitext(os.path.basename(hxms_file))[0]
            args.append(basename)

        # Coverage threshold
        args.extend(["--coverage-threshold", str(self.expfact_coverage_spin.value())])

        # Normalization method
        args.extend(["--norm-method", self.expfact_norm_method_combo.currentText()])

        self.main_window._run_script("HXMS_to_ExPfact.py", args)
