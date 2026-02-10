"""
ExPfact Suite GUI - ExPfact Fitting Tab

This module defines the user interface and logic for the 'ExPfact Fitting' tab.
It allows users to set up and run the main exPfact.py script by providing
input files, setting general parameters, and configuring the optimization backend
(Scipy or PyTorch).
"""
import os
import json
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLabel, QLineEdit,
    QPushButton, QSpinBox, QDoubleSpinBox, QCheckBox, QComboBox,
    QGroupBox, QRadioButton, QMessageBox, QFileDialog
)
from PyQt6.QtCore import pyqtSignal
from settings_manager import settings

class ExpfactTab(QWidget):
    """
    A QWidget that provides the user interface for running exPfact.py.
    """
    prefixChanged = pyqtSignal(str)

    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self.excluded_peptide_indices: list[int] = []  # Peptide indices to exclude
        self._setup_ui()

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        main_layout = QVBoxLayout(self)

        input_group = self._create_input_group()
        general_group = self._create_general_group()
        init_group = self._create_init_group()
        optimizer_group = self._create_optimizer_group()

        run_button = QPushButton("Run ExPfact Fitting")
        run_button.setObjectName("run_button_expfact")
        run_button.clicked.connect(self._run_expfact_fitting)

        main_layout.addWidget(input_group)
        main_layout.addWidget(general_group)
        main_layout.addWidget(init_group)
        main_layout.addWidget(optimizer_group)
        main_layout.addWidget(run_button)
        main_layout.addStretch()

    def _create_input_group(self):
        """Creates the 'Input Files' group box."""
        group = QGroupBox("Input Files")
        form = QFormLayout(group)

        load_settings_btn = QPushButton("Load Settings File...")
        load_settings_btn.clicked.connect(self._load_settings_file)
        form.addRow(load_settings_btn)

        self.expfact_dexp_edit = QLineEdit()
        self.expfact_ass_edit = QLineEdit()
        self.expfact_seq_edit = QLineEdit()

        hb_dexp = QHBoxLayout()
        hb_dexp.addWidget(self.expfact_dexp_edit)
        hb_dexp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.expfact_dexp_edit, "Dexp File")))
        form.addRow("Dexp File (--dexp):", hb_dexp)

        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.expfact_ass_edit)
        hb_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.expfact_ass_edit, "Assignments File")))
        form.addRow("Assignments File (--ass):", hb_ass)

        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.expfact_seq_edit)
        hb_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.expfact_seq_edit, "Sequence File")))
        form.addRow("Sequence File (--seq):", hb_seq)
        return group

    def _create_general_group(self):
        """Creates the 'General Settings' group box."""
        group = QGroupBox("General Settings")
        form = QFormLayout(group)
        self.expfact_temp_spin = QDoubleSpinBox()
        self.expfact_temp_spin.setRange(0, 500)
        self.expfact_temp_spin.setValue(300)
        self.expfact_ph_spin = QDoubleSpinBox()
        self.expfact_ph_spin.setRange(0, 14)
        self.expfact_ph_spin.setValue(7.0)
        self.expfact_penalty_spin = QDoubleSpinBox()
        self.expfact_penalty_spin.setDecimals(10)
        self.expfact_penalty_spin.setSingleStep(1e-9)
        self.expfact_penalty_spin.setValue(0)
        self.expfact_rep_spin = QSpinBox()
        self.expfact_rep_spin.setRange(1, 5000)
        self.expfact_rep_spin.setValue(1)

        max_cores = os.cpu_count() or 1
        default_cores = max(1, int(max_cores * 0.25))
        self.expfact_ncores_spin = QSpinBox()
        self.expfact_ncores_spin.setRange(1, max_cores)
        self.expfact_ncores_spin.setValue(default_cores)
        self.expfact_out_edit = QLineEdit("expfact_out")
        self.expfact_out_edit.textChanged.connect(self.prefixChanged.emit)

        form.addRow("Temperature (--temp, K):", self.expfact_temp_spin)
        form.addRow("pH (--pH):", self.expfact_ph_spin)
        form.addRow("Harmonic Penalty (--harm):", self.expfact_penalty_spin)
        form.addRow("Replicates (--rep):", self.expfact_rep_spin)
        form.addRow("Number of Cores (--ncores):", self.expfact_ncores_spin)
        form.addRow("Output File Prefix (--out):", self.expfact_out_edit)

        # N-terminal exclusion radio buttons
        self.n_term_exclude_1_radio = QRadioButton("Exclude 1st amino acid (standard)")
        self.n_term_exclude_2_radio = QRadioButton("Exclude 1st and 2nd amino acids")
        self.n_term_exclude_1_radio.setChecked(True)  # Default to 1

        n_term_layout = QVBoxLayout()
        n_term_layout.addWidget(self.n_term_exclude_1_radio)
        n_term_layout.addWidget(self.n_term_exclude_2_radio)
        form.addRow("N-terminal Exclusion (--n-term-exclude):", n_term_layout)

        # Peptide exclusion button and status label
        self.peptide_exclusion_btn = QPushButton("Select Peptides to Exclude...")
        self.peptide_exclusion_btn.clicked.connect(self._open_peptide_exclusion_dialog)
        form.addRow("Peptide Exclusion:", self.peptide_exclusion_btn)

        self.peptide_exclusion_label = QLabel("All peptides are included by default.")
        form.addRow("", self.peptide_exclusion_label)

        return group

    def _create_init_group(self):
        """Creates the 'Initialization' group box."""
        group = QGroupBox("Initialization")
        form = QFormLayout(group)

        self.expfact_pfact_cb = QCheckBox("Enable Initial Pfact File")
        self.expfact_pfact_edit = QLineEdit()
        self.expfact_pfact_edit.setEnabled(False)
        self.pfact_browse_btn = QPushButton("Browse...")
        self.pfact_browse_btn.setEnabled(False)
        self.expfact_pfact_cb.toggled.connect(self.expfact_pfact_edit.setEnabled)
        self.expfact_pfact_cb.toggled.connect(self.pfact_browse_btn.setEnabled)
        self.pfact_browse_btn.clicked.connect(lambda: self.main_window._browse_file(self.expfact_pfact_edit, "Pfact File"))
        hb_pfact = QHBoxLayout()
        hb_pfact.addWidget(self.expfact_pfact_edit)
        hb_pfact.addWidget(self.pfact_browse_btn)
        form.addRow(self.expfact_pfact_cb, hb_pfact)

        # Perturbation options (only enabled when pfact file is enabled)
        self.expfact_perturb_cb = QCheckBox("Enable Perturbation (±std around initial values)")
        self.expfact_perturb_cb.setEnabled(False)
        self.expfact_perturb_cb.setChecked(False)

        self.expfact_perturb_std_spin = QDoubleSpinBox()
        self.expfact_perturb_std_spin.setRange(0.01, 10.0)
        self.expfact_perturb_std_spin.setDecimals(2)
        self.expfact_perturb_std_spin.setSingleStep(0.1)
        self.expfact_perturb_std_spin.setValue(1.0)
        self.expfact_perturb_std_spin.setEnabled(False)

        self.expfact_perturb_dist_combo = QComboBox()
        self.expfact_perturb_dist_combo.addItems(["normal", "uniform"])
        self.expfact_perturb_dist_combo.setCurrentText("normal")
        self.expfact_perturb_dist_combo.setEnabled(False)

        # Connect pfact checkbox to enable/disable perturbation checkbox
        self.expfact_pfact_cb.toggled.connect(self._update_perturb_enabled)
        # Connect perturbation checkbox to enable/disable std and dist controls
        self.expfact_perturb_cb.toggled.connect(self.expfact_perturb_std_spin.setEnabled)
        self.expfact_perturb_cb.toggled.connect(self.expfact_perturb_dist_combo.setEnabled)

        perturb_layout = QHBoxLayout()
        perturb_layout.addWidget(QLabel("Std:"))
        perturb_layout.addWidget(self.expfact_perturb_std_spin)
        perturb_layout.addWidget(QLabel("Distribution:"))
        perturb_layout.addWidget(self.expfact_perturb_dist_combo)
        form.addRow(self.expfact_perturb_cb, perturb_layout)

        self.expfact_rand_cb = QCheckBox("Enable Random Search")
        self.expfact_rand_cb.setChecked(False)
        self.expfact_rand_spin = QSpinBox()
        self.expfact_rand_spin.setRange(0, 100000)
        self.expfact_rand_spin.setValue(1000)
        self.expfact_rand_spin.setEnabled(False)
        self.expfact_rand_cb.toggled.connect(self.expfact_rand_spin.setEnabled)
        self.expfact_rand_cb.toggled.connect(self._update_init_mutual_exclusion)
        form.addRow(self.expfact_rand_cb, self.expfact_rand_spin)
        return group

    def _update_perturb_enabled(self, pfact_enabled):
        """Enable/disable perturbation controls based on pfact checkbox state."""
        self.expfact_perturb_cb.setEnabled(pfact_enabled)
        if not pfact_enabled:
            self.expfact_perturb_cb.setChecked(False)
            self.expfact_perturb_std_spin.setEnabled(False)
            self.expfact_perturb_dist_combo.setEnabled(False)
        # Update mutual exclusion
        self._update_init_mutual_exclusion()

    def _update_init_mutual_exclusion(self):
        """Ensure pfact file and random search are mutually exclusive."""
        pfact_checked = self.expfact_pfact_cb.isChecked()
        rand_checked = self.expfact_rand_cb.isChecked()

        # If pfact is checked, disable random search
        if pfact_checked:
            self.expfact_rand_cb.setEnabled(False)
            self.expfact_rand_cb.setChecked(False)
            self.expfact_rand_spin.setEnabled(False)
        else:
            self.expfact_rand_cb.setEnabled(True)

        # If random search is checked, disable pfact
        if rand_checked:
            self.expfact_pfact_cb.setEnabled(False)
            self.expfact_pfact_cb.setChecked(False)
            self.expfact_pfact_edit.setEnabled(False)
            self.pfact_browse_btn.setEnabled(False)
        else:
            self.expfact_pfact_cb.setEnabled(True)

    def _create_optimizer_group(self):
        """Creates the 'Optimizer Backend' group box."""
        group = QGroupBox("Optimizer Backend")
        layout = QVBoxLayout(group)
        self.scipy_radio = QRadioButton("Scipy")
        self.torch_radio = QRadioButton("PyTorch (Entropy-SGD)")
        self.scipy_radio.setChecked(True)
        radio_hbox = QHBoxLayout()
        radio_hbox.addWidget(self.scipy_radio)
        radio_hbox.addWidget(self.torch_radio)
        layout.addLayout(radio_hbox)

        self.scipy_params_box = QGroupBox("Scipy Parameters")
        scipy_form = QFormLayout(self.scipy_params_box)

        self.scipy_method_combo = QComboBox()
        self.scipy_method_combo.addItems(["trust-constr", "L-BFGS-B", "Powell"])
        self.scipy_method_combo.setCurrentText(settings.default_optimizer)
        scipy_form.addRow("Optimizer Method:", self.scipy_method_combo)

        self.expfact_tol_spin = QDoubleSpinBox()
        self.expfact_tol_spin.setDecimals(10)
        self.expfact_tol_spin.setSingleStep(1e-9)
        self.expfact_tol_spin.setValue(1e-10)
        scipy_form.addRow("Tolerance (--tol):", self.expfact_tol_spin)

        self.scipy_method_combo.currentTextChanged.connect(self._update_tolerance_default)
        # Update tolerance to match the default optimizer from settings
        self._update_tolerance_default(settings.default_optimizer)
        layout.addWidget(self.scipy_params_box)

        self._create_torch_params_box(layout)
        self.torch_params_box.setVisible(False)
        self.scipy_radio.toggled.connect(self.scipy_params_box.setVisible)
        self.torch_radio.toggled.connect(self.torch_params_box.setVisible)
        return group

    def _create_torch_params_box(self, parent_layout):
        """Creates the group box for PyTorch parameters."""
        self.torch_params_box = QGroupBox("PyTorch (Entropy-SGD) Parameters")
        main_torch_layout = QVBoxLayout(self.torch_params_box)
        basic_params_form = QFormLayout()
        self.torch_n_outer_spin = QSpinBox()
        self.torch_n_outer_spin.setRange(100, 100000)
        self.torch_n_outer_spin.setValue(4000)
        self.torch_L_spin = QSpinBox()
        self.torch_L_spin.setRange(1, 100)
        self.torch_L_spin.setValue(15)
        self.torch_lr_spin = QDoubleSpinBox()
        self.torch_lr_spin.setDecimals(4)
        self.torch_lr_spin.setSingleStep(0.1)
        self.torch_lr_spin.setValue(1.0)
        self.torch_eta_spin = QDoubleSpinBox()
        self.torch_eta_spin.setDecimals(4)
        self.torch_eta_spin.setSingleStep(0.1)
        self.torch_eta_spin.setValue(0.5)
        self.torch_clip_spin = QDoubleSpinBox()
        self.torch_clip_spin.setDecimals(2)
        self.torch_clip_spin.setSingleStep(0.1)
        self.torch_clip_spin.setValue(0.0)
        self.torch_force_cpu_cb = QCheckBox("Force CPU (even if GPU available)")

        basic_params_form.addRow("Outer Iterations:", self.torch_n_outer_spin)
        basic_params_form.addRow("Langevin Steps (L):", self.torch_L_spin)
        basic_params_form.addRow("Outer Learning Rate (η):", self.torch_lr_spin)
        basic_params_form.addRow("Inner SGLD Step (η'):", self.torch_eta_spin)
        basic_params_form.addRow("Gradient Clip Value:", self.torch_clip_spin)
        basic_params_form.addRow(self.torch_force_cpu_cb)
        main_torch_layout.addLayout(basic_params_form)

        gamma_group = QGroupBox("Gamma (γ) Schedule")
        gamma_layout = QFormLayout(gamma_group)
        self.gamma_schedule_combo = QComboBox()
        self.gamma_schedule_combo.addItems(["Fixed", "Hybrid Two-Phase", "Exponential", "Saturating"])
        gamma_layout.addRow("Schedule:", self.gamma_schedule_combo)
        self.fixed_box = self._create_fixed_gamma_box()
        self.exp_box = self._create_exp_gamma_box()
        self.sat_box = self._create_sat_gamma_box()
        self.hybrid_box = self._create_hybrid_gamma_box()
        gamma_layout.addWidget(self.fixed_box)
        gamma_layout.addWidget(self.exp_box)
        gamma_layout.addWidget(self.sat_box)
        gamma_layout.addWidget(self.hybrid_box)
        self.gamma_schedule_combo.currentTextChanged.connect(self._update_gamma_box_visibility)
        self._update_gamma_box_visibility("Fixed")
        main_torch_layout.addWidget(gamma_group)
        parent_layout.addWidget(self.torch_params_box)

    def _update_gamma_box_visibility(self, text):
        """Shows/hides gamma schedule options based on combo box selection."""
        self.fixed_box.setVisible(text == "Fixed")
        self.exp_box.setVisible(text.startswith("Exponential"))
        self.sat_box.setVisible(text.startswith("Saturating"))
        self.hybrid_box.setVisible(text == "Hybrid Two-Phase")

    def _update_tolerance_default(self, method):
        """Updates tolerance default value based on selected optimizer method."""
        if method == "L-BFGS-B":
            self.expfact_tol_spin.setValue(1e-6)
        elif method == "trust-constr":
            self.expfact_tol_spin.setValue(1e-10)
        elif method == "Powell":
            self.expfact_tol_spin.setValue(0)

    def on_settings_changed(self):
        """Handle settings changes - update default optimizer and tolerance."""
        new_optimizer = settings.default_optimizer
        self.scipy_method_combo.setCurrentText(new_optimizer)
        self._update_tolerance_default(new_optimizer)

    def _create_fixed_gamma_box(self):
        """Creates the UI for a fixed gamma value."""
        box = QWidget()
        form = QFormLayout(box)
        form.setContentsMargins(0,0,0,0)
        self.torch_gamma_fixed_spin = QDoubleSpinBox()
        self.torch_gamma_fixed_spin.setDecimals(8)
        self.torch_gamma_fixed_spin.setSingleStep(1e-6)
        self.torch_gamma_fixed_spin.setValue(1e-5)
        form.addRow("Fixed Gamma:", self.torch_gamma_fixed_spin)
        return box

    def _create_exp_gamma_box(self):
        """Creates the UI for an exponential gamma schedule."""
        box = QWidget()
        form = QFormLayout(box)
        form.setContentsMargins(0,0,0,0)
        self.torch_gamma_exp_start = QDoubleSpinBox()
        self.torch_gamma_exp_start.setDecimals(8)
        self.torch_gamma_exp_start.setSingleStep(1e-7)
        self.torch_gamma_exp_start.setValue(8e-6)
        self.torch_gamma_exp_end = QDoubleSpinBox()
        self.torch_gamma_exp_end.setDecimals(8)
        self.torch_gamma_exp_end.setSingleStep(1e-6)
        self.torch_gamma_exp_end.setValue(1.5e-5)
        form.addRow("Start Gamma:", self.torch_gamma_exp_start)
        form.addRow("End Gamma:", self.torch_gamma_exp_end)
        return box

    def _create_sat_gamma_box(self):
        """Creates the UI for a saturating gamma schedule."""
        box = QWidget()
        form = QFormLayout(box)
        form.setContentsMargins(0,0,0,0)
        self.torch_gamma_sat_max = QDoubleSpinBox()
        self.torch_gamma_sat_max.setDecimals(8)
        self.torch_gamma_sat_max.setSingleStep(1e-6)
        self.torch_gamma_sat_max.setValue(1.8e-5)
        self.torch_gamma_sat_tau = QSpinBox()
        self.torch_gamma_sat_tau.setRange(100, 10000)
        self.torch_gamma_sat_tau.setValue(1200)
        form.addRow("Gamma Max (γ_max):", self.torch_gamma_sat_max)
        form.addRow("Time Constant (τ):", self.torch_gamma_sat_tau)
        return box

    def _create_hybrid_gamma_box(self):
        """Creates the UI for a hybrid two-phase gamma schedule."""
        box = QWidget()
        form = QFormLayout(box)
        form.setContentsMargins(0,0,0,0)
        self.torch_gamma_h_p1_gamma = QDoubleSpinBox()
        self.torch_gamma_h_p1_gamma.setDecimals(8)
        self.torch_gamma_h_p1_gamma.setSingleStep(1e-7)
        self.torch_gamma_h_p1_gamma.setValue(5e-6)
        self.torch_gamma_h_p1_dur = QSpinBox()
        self.torch_gamma_h_p1_dur.setRange(0, 100000)
        self.torch_gamma_h_p1_dur.setValue(1000)
        self.torch_gamma_h_p2_gamma = QDoubleSpinBox()
        self.torch_gamma_h_p2_gamma.setDecimals(8)
        self.torch_gamma_h_p2_gamma.setSingleStep(1e-6)
        self.torch_gamma_h_p2_gamma.setValue(1.2e-5)
        self.torch_gamma_h_trans = QSpinBox()
        self.torch_gamma_h_trans.setRange(0, 100000)
        self.torch_gamma_h_trans.setValue(500)
        form.addRow("Phase 1 Gamma:", self.torch_gamma_h_p1_gamma)
        form.addRow("Phase 1 Duration:", self.torch_gamma_h_p1_dur)
        form.addRow("Phase 2 Gamma:", self.torch_gamma_h_p2_gamma)
        form.addRow("Transition Steps:", self.torch_gamma_h_trans)
        return box

    def _open_peptide_exclusion_dialog(self):
        """Open dialog to select peptides to exclude from fitting."""
        import sys
        from pathlib import Path

        # Add python directory to path for imports
        python_dir = Path(__file__).parent.parent.parent / "python"
        if str(python_dir) not in sys.path:
            sys.path.insert(0, str(python_dir))

        from read import read_assignments, read_seq
        from widgets.peptide_exclusion_dialog import PeptideExclusionDialog
        from PyQt6.QtWidgets import QDialog

        # Check if assignments file is specified
        ass_file = self.expfact_ass_edit.text().strip()
        if not ass_file:
            QMessageBox.warning(
                self,
                "No Assignments File",
                "Please select an assignments file first."
            )
            return

        # Read assignments file
        try:
            assignments = read_assignments(ass_file)
        except Exception as e:
            QMessageBox.warning(
                self,
                "Error Reading Assignments",
                f"Could not read assignments file:\n{e}"
            )
            return

        # Read sequence file (optional, for displaying peptide sequences)
        sequence = None
        seq_file = self.expfact_seq_edit.text().strip()
        if seq_file:
            try:
                sequence = read_seq(seq_file)
            except Exception:
                pass  # Continue without sequence display

        # Convert assignments to list of tuples (index, start, end)
        peptides = [(int(a[0]), int(a[1]), int(a[2])) for a in assignments]

        # Open dialog
        dialog = PeptideExclusionDialog(peptides, sequence, self)
        dialog.set_excluded(self.excluded_peptide_indices)  # Restore previous selection

        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.excluded_peptide_indices = dialog.get_excluded_indices()
            self._update_exclusion_label()

    def _update_exclusion_label(self):
        """Update the label showing current peptide exclusion status."""
        if self.excluded_peptide_indices:
            count = len(self.excluded_peptide_indices)
            # Show first few indices, truncate if too many
            if count <= 5:
                indices_str = ", ".join(str(i) for i in self.excluded_peptide_indices)
            else:
                indices_str = ", ".join(str(i) for i in self.excluded_peptide_indices[:5]) + "..."
            self.peptide_exclusion_label.setText(
                f"Excluding {count} peptide(s): [{indices_str}]"
            )
        else:
            self.peptide_exclusion_label.setText("All peptides included")

    def _load_settings_file(self):
        """Open a file dialog to load a _settings.txt file and populate the form."""
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Load Settings File", "",
            "Settings Files (*_settings.txt);;All Files (*)"
        )
        if not file_path:
            return

        import sys
        from pathlib import Path

        python_dir = Path(__file__).parent.parent.parent / "python"
        if str(python_dir) not in sys.path:
            sys.path.insert(0, str(python_dir))

        from read import read_fitting_settings

        try:
            config = read_fitting_settings(file_path)
        except Exception as e:
            QMessageBox.warning(
                self, "Error Loading Settings",
                f"Could not parse settings file:\n{e}"
            )
            return

        self._populate_from_config(config)

        # Notify user about fields not represented in the GUI
        if config.get("weights_file"):
            QMessageBox.information(
                self, "Note",
                f"The settings file references a weights file:\n"
                f"{config['weights_file']}\n\n"
                "This field is not part of the GUI form and was skipped."
            )

    def _populate_from_config(self, config):
        """Populate all form widgets from a config dict returned by read_fitting_settings()."""
        # --- Input files ---
        if config.get("dexp_file"):
            self.expfact_dexp_edit.setText(config["dexp_file"])
        if config.get("assignments"):
            self.expfact_ass_edit.setText(config["assignments"])
        if config.get("sequence_file"):
            self.expfact_seq_edit.setText(config["sequence_file"])

        # --- General settings ---
        if config.get("output"):
            self.expfact_out_edit.setText(config["output"])
        if config.get("temperature") is not None:
            self.expfact_temp_spin.setValue(config["temperature"])
        if config.get("pH") is not None:
            self.expfact_ph_spin.setValue(config["pH"])
        if config.get("harmonic_factor") is not None:
            self.expfact_penalty_spin.setValue(config["harmonic_factor"])
        if config.get("n_rep") is not None:
            self.expfact_rep_spin.setValue(config["n_rep"])
        if config.get("n_cores") is not None:
            self.expfact_ncores_spin.setValue(config["n_cores"])

        # N-terminal exclusion
        n_term = config.get("n_term_exclude", 1)
        if n_term == 2:
            self.n_term_exclude_2_radio.setChecked(True)
        else:
            self.n_term_exclude_1_radio.setChecked(True)

        # Excluded peptides
        exclude_str = config.get("exclude")
        if exclude_str:
            self.excluded_peptide_indices = [int(x) for x in exclude_str.split(",")]
            self._update_exclusion_label()
        else:
            self.excluded_peptide_indices = []
            self._update_exclusion_label()

        # --- Initialization (mutual exclusion: reset both first) ---
        self.expfact_pfact_cb.setChecked(False)
        self.expfact_rand_cb.setChecked(False)

        pfact_file = config.get("pfact")
        rand_steps = config.get("random_search_steps", 0)

        if pfact_file:
            self.expfact_pfact_cb.setChecked(True)
            self.expfact_pfact_edit.setText(pfact_file)
            # Perturbation
            if config.get("perturb_std") is not None:
                self.expfact_perturb_cb.setChecked(True)
                self.expfact_perturb_std_spin.setValue(config["perturb_std"])
                if config.get("perturb_dist"):
                    self.expfact_perturb_dist_combo.setCurrentText(config["perturb_dist"])
            else:
                self.expfact_perturb_cb.setChecked(False)
        elif rand_steps > 0:
            self.expfact_rand_cb.setChecked(True)
            self.expfact_rand_spin.setValue(rand_steps)

        # --- Optimizer backend ---
        if config.get("use_torch"):
            self.torch_radio.setChecked(True)
            torch_opts = config.get("torch_opts", {})
            if "n_outer" in torch_opts:
                self.torch_n_outer_spin.setValue(int(torch_opts["n_outer"]))
            if "L" in torch_opts:
                self.torch_L_spin.setValue(int(torch_opts["L"]))
            if "lr" in torch_opts:
                self.torch_lr_spin.setValue(float(torch_opts["lr"]))
            if "eta" in torch_opts:
                self.torch_eta_spin.setValue(float(torch_opts["eta"]))
            if "grad_clip_value" in torch_opts:
                self.torch_clip_spin.setValue(float(torch_opts["grad_clip_value"]))
        else:
            self.scipy_radio.setChecked(True)
            if config.get("method"):
                self.scipy_method_combo.setCurrentText(config["method"])
            if config.get("tolerance") is not None:
                self.expfact_tol_spin.setValue(config["tolerance"])

    def _run_expfact_fitting(self):
        """Gathers settings and tells the main window to run the script."""
        if not all([self.expfact_dexp_edit.text(), self.expfact_ass_edit.text(), self.expfact_seq_edit.text(), self.expfact_out_edit.text()]):
            QMessageBox.warning(self, "Input Error", "Dexp, Assignments, Sequence, and Output Prefix are required.")
            return

        # Determine n_term_exclude value from radio buttons
        n_term_exclude = 1 if self.n_term_exclude_1_radio.isChecked() else 2

        args = [
            "--dexp", self.expfact_dexp_edit.text(),
            "--ass", self.expfact_ass_edit.text(),
            "--seq", self.expfact_seq_edit.text(),
            "--temp", str(self.expfact_temp_spin.value()),
            "--pH", str(self.expfact_ph_spin.value()),
            "--harm", f"{self.expfact_penalty_spin.value():.10e}",
            "--rep", str(self.expfact_rep_spin.value()),
            "--ncores", str(self.expfact_ncores_spin.value()),
            "--out", self.expfact_out_edit.text(),
            "--n-term-exclude", str(n_term_exclude)
        ]

        if self.expfact_pfact_cb.isChecked() and self.expfact_pfact_edit.text():
            args.extend(["--pfact", self.expfact_pfact_edit.text()])
            if self.expfact_perturb_cb.isChecked():
                args.extend(["--perturb-std", str(self.expfact_perturb_std_spin.value())])
                args.extend(["--perturb-dist", self.expfact_perturb_dist_combo.currentText()])

        if self.expfact_rand_cb.isChecked():
            args.extend(["--rand", str(self.expfact_rand_spin.value())])

        # Add excluded peptides if any
        if self.excluded_peptide_indices:
            exclude_str = ",".join(str(i) for i in self.excluded_peptide_indices)
            args.extend(["--exclude", exclude_str])

        if self.scipy_radio.isChecked():
            args.extend(["--method", self.scipy_method_combo.currentText()])
            args.extend(["--tol", f"{self.expfact_tol_spin.value():.1e}"])
        elif self.torch_radio.isChecked():
            args.append("--torch")
            if self.torch_force_cpu_cb.isChecked():
                args.append("--force-cpu")

            torch_opts = {
                "n_outer": self.torch_n_outer_spin.value(),
                "L": self.torch_L_spin.value(),
                "lr": self.torch_lr_spin.value(),
                "eta": self.torch_eta_spin.value(),
                "grad_clip_value": self.torch_clip_spin.value()
            }
            schedule = self.gamma_schedule_combo.currentText()
            if schedule == "Fixed":
                torch_opts["gamma"] = self.torch_gamma_fixed_spin.value()
            else:
                scoping_dict = {}
                if "Exponential" in schedule:
                    scoping_dict = {"schedule": "exponential", "start": self.torch_gamma_exp_start.value(), "end": self.torch_gamma_exp_end.value()}
                elif "Saturating" in schedule:
                    scoping_dict = {"schedule": "saturating", "gamma_max": self.torch_gamma_sat_max.value(), "tau": self.torch_gamma_sat_tau.value()}
                elif "Hybrid" in schedule:
                    scoping_dict = {"schedule": "hybrid", "phase1_gamma": self.torch_gamma_h_p1_gamma.value(), "phase1_duration": self.torch_gamma_h_p1_dur.value(), "phase2_gamma": self.torch_gamma_h_p2_gamma.value(), "transition_steps": self.torch_gamma_h_trans.value()}
                torch_opts["gamma_scoping"] = scoping_dict
            args.extend(["--torch_opts", json.dumps(torch_opts)])

        # Add bounds from settings
        args.extend(["--lower-bound", str(settings.pfact_lower_bound)])
        args.extend(["--upper-bound", str(settings.pfact_upper_bound)])

        self.main_window._run_script("exPfact.py", args)
