# gui2.py

import sys
import os
import json
from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QTabWidget, QWidget, QVBoxLayout, QHBoxLayout,
    QFormLayout, QLabel, QLineEdit, QPushButton, QFileDialog, QSpinBox,
    QDoubleSpinBox, QCheckBox, QComboBox, QTextEdit, QMessageBox, QStatusBar,
    QGroupBox, QRadioButton
)
from PyQt6.QtCore import QProcess, Qt
from PyQt6.QtGui import QPixmap

# --- Configuration ---
GUI_APP_LOCATION = os.path.dirname(os.path.abspath(__file__))
SCRIPT_DIR = os.path.join(os.path.dirname(GUI_APP_LOCATION), 'python')
R_SCRIPT_DIR_RELATIVE_TO_PY_SCRIPT = "../R"

# --- Change CWD to project root, then to 'results' subdirectory ---
PROJECT_ROOT = os.path.dirname(GUI_APP_LOCATION)
os.chdir(PROJECT_ROOT)
RESULTS_DIR = os.path.join(PROJECT_ROOT, 'results')
os.makedirs(RESULTS_DIR, exist_ok=True)
os.chdir(RESULTS_DIR)

# --- Helper function to get full script path ---
def get_script_path(script_name):
    return os.path.join(SCRIPT_DIR, script_name)

class ExPfactGUI(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("ExPfact Suite GUI")
        self.setGeometry(100, 100, 900, 700)

        self.process = None

        self.central_widget = QWidget()
        self.setCentralWidget(self.central_widget)
        self.main_layout = QVBoxLayout(self.central_widget)

        self.tab_widget = QTabWidget()
        self.main_layout.addWidget(self.tab_widget)

        self._create_expfact_tab()
        self._create_md2pfact_tab()
        self._create_pfact2dpred_tab()
        self._create_isotopes_tab()
        self._create_utilities_tab()

        self.log_output_area = QTextEdit()
        self.log_output_area.setReadOnly(True)
        self.main_layout.addWidget(self.log_output_area, 1)

        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)
        self.status_bar.showMessage("ExPfact Suite GUI Ready.")

    # --- Core Methods (Unchanged) ---
    def _log_message(self, message, is_error=False):
        if is_error:
            self.log_output_area.append(f"<font color='red'>{message.strip()}</font>")
        else:
            self.log_output_area.append(message.strip())
        self.log_output_area.ensureCursorVisible()

    def _browse_file(self, line_edit, caption="Open File", file_filter="All Files (*.*)"):
        file_name, _ = QFileDialog.getOpenFileName(self, caption, "", file_filter)
        if file_name:
            line_edit.setText(file_name)

    def _browse_directory(self, line_edit, caption="Select Directory"):
        dir_name = QFileDialog.getExistingDirectory(self, caption)
        if dir_name:
            line_edit.setText(dir_name)

    def _run_script(self, script_name, args_list, script_is_python=True):
        if self.process and self.process.state() == QProcess.ProcessState.Running:
            QMessageBox.warning(self, "Process Busy", "Another process is already running.")
            return
        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.process.readyReadStandardOutput.connect(self._handle_stdout)
        self.process.finished.connect(self._process_finished)
        full_script_path = get_script_path(script_name)
        if script_is_python and not os.path.exists(full_script_path):
            self._log_message(f"ERROR: Python script not found: {full_script_path}", is_error=True)
            self.status_bar.showMessage(f"Error: Script not found: {script_name}")
            self.process = None
            return
        executable = "python"
        effective_args = [full_script_path] + args_list
        command_display = f"{executable} {full_script_path} {' '.join(args_list)}"
        self._log_message(f"Running: {command_display}")
        self.status_bar.showMessage(f"Running {script_name}...")
        self._toggle_run_buttons(enable=False)
        self.process.start(executable, effective_args)

    def _toggle_run_buttons(self, enable=True):
        for i in range(self.tab_widget.count()):
            tab_content = self.tab_widget.widget(i)
            buttons = tab_content.findChildren(QPushButton)
            for button in buttons:
                if "run_" in button.objectName().lower() or \
                   "calculate" in button.text().lower() or \
                   "process" in button.text().lower() or \
                   "generate" in button.text().lower():
                    button.setEnabled(enable)

    def _handle_stdout(self):
        data = self.process.readAllStandardOutput().data().decode().strip()
        if data:
            self._log_message(data)

    def _process_finished(self, exit_code, exit_status):
        self._toggle_run_buttons(enable=True)
        if exit_status == QProcess.ExitStatus.CrashExit:
            self._log_message("Process crashed.", is_error=True)
            self.status_bar.showMessage("Process crashed.")
        elif exit_code != 0:
            self._log_message(f"Process finished with error code: {exit_code}.", is_error=True)
            self.status_bar.showMessage(f"Process failed (code: {exit_code}).")
        else:
            self._log_message("Process finished successfully.")
            self.status_bar.showMessage("Process completed.")
        active_tab_text = self.tab_widget.tabText(self.tab_widget.currentIndex())
        if active_tab_text == "MD to Pfact" and hasattr(self, 'md2pfact_out_edit') and \
           self.md2pfact_out_edit.text() and exit_code == 0:
            plot_path = f"{self.md2pfact_out_edit.text()}_avg.png"
            if os.path.exists(plot_path):
                self._display_md_plot(plot_path)
            else:
                self._log_message(f"Plot not found: {plot_path}", is_error=True)
        self.process = None

    # --- ExPfact Tab ---
    def _create_expfact_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        
        input_group = QGroupBox("Input Files")
        input_form = QFormLayout(input_group)
        self.expfact_dexp_edit = QLineEdit()
        self.expfact_dexp_browse = QPushButton("Browse...")
        self.expfact_dexp_browse.clicked.connect(lambda: self._browse_file(self.expfact_dexp_edit, "Dexp File", "Data Files (*.dexp *.txt *.dat);;All Files (*.*)"))
        hb_dexp = QHBoxLayout(); hb_dexp.addWidget(self.expfact_dexp_edit); hb_dexp.addWidget(self.expfact_dexp_browse)
        input_form.addRow("Dexp File (--dexp):", hb_dexp)
        self.expfact_ass_edit = QLineEdit()
        self.expfact_ass_browse = QPushButton("Browse...")
        self.expfact_ass_browse.clicked.connect(lambda: self._browse_file(self.expfact_ass_edit, "Assignments File", "List Files (*.ass *.list *.txt);;All Files (*.*)"))
        hb_ass = QHBoxLayout(); hb_ass.addWidget(self.expfact_ass_edit); hb_ass.addWidget(self.expfact_ass_browse)
        input_form.addRow("Assignments File (--ass):", hb_ass)
        self.expfact_seq_edit = QLineEdit()
        self.expfact_seq_browse = QPushButton("Browse...")
        self.expfact_seq_browse.clicked.connect(lambda: self._browse_file(self.expfact_seq_edit, "Sequence File", "Sequence Files (*.seq *.fasta *.txt);;All Files (*.*)"))
        hb_seq = QHBoxLayout(); hb_seq.addWidget(self.expfact_seq_edit); hb_seq.addWidget(self.expfact_seq_browse)
        input_form.addRow("Sequence File (--seq):", hb_seq)

        general_group = QGroupBox("General Settings")
        general_form = QFormLayout(general_group)
        self.expfact_temp_spin = QDoubleSpinBox(); self.expfact_temp_spin.setRange(0, 500); self.expfact_temp_spin.setValue(300)
        general_form.addRow("Temperature (--temp, K):", self.expfact_temp_spin)
        self.expfact_ph_spin = QDoubleSpinBox(); self.expfact_ph_spin.setRange(0, 14); self.expfact_ph_spin.setValue(7.0)
        general_form.addRow("pH (--pH):", self.expfact_ph_spin)
        self.expfact_penalty_spin = QDoubleSpinBox()
        self.expfact_penalty_spin.setDecimals(12)        
        self.expfact_penalty_spin.setRange(0.0, 1e300)   
        self.expfact_penalty_spin.setSingleStep(1e-9)    
        self.expfact_penalty_spin.setValue(0.0)         
        general_form.addRow("Penalty Factor (--harm):", self.expfact_penalty_spin)
        self.expfact_rep_spin = QSpinBox(); self.expfact_rep_spin.setRange(1, 100); self.expfact_rep_spin.setValue(1)
        general_form.addRow("Replicates (--rep):", self.expfact_rep_spin)
        self.expfact_ncores_spin = QSpinBox(); self.expfact_ncores_spin.setRange(1, os.cpu_count() or 1); self.expfact_ncores_spin.setValue(1)
        general_form.addRow("Number of Cores (--ncores):", self.expfact_ncores_spin)
        self.expfact_out_edit = QLineEdit("pfact_out")
        general_form.addRow("Output File Prefix (--out):", self.expfact_out_edit)
        
        init_group = QGroupBox("Initialization")
        init_form = QFormLayout(init_group)
        self.expfact_pfact_cb = QCheckBox("Enable Initial Pfact File")
        self.expfact_pfact_edit = QLineEdit(); self.expfact_pfact_edit.setEnabled(False)
        self.expfact_pfact_browse = QPushButton("Browse..."); self.expfact_pfact_browse.setEnabled(False)
        self.expfact_pfact_cb.toggled.connect(self.expfact_pfact_edit.setEnabled)
        self.expfact_pfact_cb.toggled.connect(self.expfact_pfact_browse.setEnabled)
        self.expfact_pfact_browse.clicked.connect(lambda: self._browse_file(self.expfact_pfact_edit, "Pfact File", "Pfact Files (*.pfact *.txt);;All Files (*.*)"))
        hb_pfact = QHBoxLayout(); hb_pfact.addWidget(self.expfact_pfact_edit); hb_pfact.addWidget(self.expfact_pfact_browse)
        init_form.addRow(self.expfact_pfact_cb, hb_pfact)
        self.expfact_rand_cb = QCheckBox("Enable Random Search Steps")
        self.expfact_rand_spin = QSpinBox(); self.expfact_rand_spin.setRange(0, 100000); self.expfact_rand_spin.setValue(1000); self.expfact_rand_spin.setEnabled(False)
        self.expfact_rand_cb.toggled.connect(self.expfact_rand_spin.setEnabled)
        init_form.addRow(self.expfact_rand_cb, self.expfact_rand_spin)

        optimizer_group = QGroupBox("Optimizer Backend")
        optimizer_layout = QVBoxLayout(optimizer_group)
        self.scipy_radio = QRadioButton("Scipy (L-BFGS-B)")
        self.torch_radio = QRadioButton("PyTorch (Entropy-SGD)")
        self.scipy_radio.setChecked(True)
        radio_hbox = QHBoxLayout(); radio_hbox.addWidget(self.scipy_radio); radio_hbox.addWidget(self.torch_radio)
        optimizer_layout.addLayout(radio_hbox)

        self.scipy_params_box = QGroupBox("Scipy Parameters")
        scipy_form = QFormLayout(self.scipy_params_box)
        self.expfact_tol_spin = QDoubleSpinBox(); self.expfact_tol_spin.setDecimals(8); self.expfact_tol_spin.setSingleStep(1e-7); self.expfact_tol_spin.setValue(1e-6)
        scipy_form.addRow("Tolerance (--tol):", self.expfact_tol_spin)
        optimizer_layout.addWidget(self.scipy_params_box)

        self.torch_params_box = QGroupBox("PyTorch (Entropy-SGD) Parameters")
        torch_form = QFormLayout(self.torch_params_box)
        self.torch_n_outer_spin = QSpinBox(); self.torch_n_outer_spin.setRange(100, 100000); self.torch_n_outer_spin.setValue(4000)
        self.torch_L_spin = QSpinBox(); self.torch_L_spin.setRange(1, 100); self.torch_L_spin.setValue(15)
        self.torch_lr_spin = QDoubleSpinBox(); self.torch_lr_spin.setDecimals(5); self.torch_lr_spin.setSingleStep(1e-4); self.torch_lr_spin.setValue(5e-4)
        self.torch_gamma_spin = QDoubleSpinBox(); self.torch_gamma_spin.setDecimals(5); self.torch_gamma_spin.setSingleStep(1e-4); self.torch_gamma_spin.setValue(1e-3)
        self.torch_eta_spin = QDoubleSpinBox(); self.torch_eta_spin.setDecimals(5); self.torch_eta_spin.setSingleStep(1e-4); self.torch_eta_spin.setValue(5e-3)
        self.torch_clip_spin = QDoubleSpinBox(); self.torch_clip_spin.setDecimals(2); self.torch_clip_spin.setSingleStep(0.1); self.torch_clip_spin.setValue(1.0)
        torch_form.addRow("Outer Epochs (n_outer):", self.torch_n_outer_spin)
        torch_form.addRow("Langevin Steps (L):", self.torch_L_spin)
        torch_form.addRow("Outer Learning Rate (lr):", self.torch_lr_spin)
        torch_form.addRow("Scope Parameter (gamma):", self.torch_gamma_spin)
        torch_form.addRow("Inner Learning Rate (eta):", self.torch_eta_spin)
        torch_form.addRow("Gradient Clip Value:", self.torch_clip_spin)
        self.torch_force_cpu_cb = QCheckBox("Force CPU (even if GPU available)")
        torch_form.addRow(self.torch_force_cpu_cb)
        optimizer_layout.addWidget(self.torch_params_box)
        self.torch_params_box.setVisible(False)
        self.scipy_radio.toggled.connect(self.scipy_params_box.setVisible)
        self.torch_radio.toggled.connect(self.torch_params_box.setVisible)

        layout.addWidget(input_group)
        layout.addWidget(general_group)
        layout.addWidget(init_group)
        layout.addWidget(optimizer_group)
        run_button = QPushButton("Run ExPfact Fitting")
        run_button.setObjectName("run_button_expfact")
        run_button.clicked.connect(self._run_expfact_fitting)
        layout.addWidget(run_button)
        layout.addStretch()
        self.tab_widget.addTab(tab, "ExPfact Fitting")

    # --- Other Tab Creation Methods (Correctly Formatted) ---
    def _create_md2pfact_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form_layout = QFormLayout()

        self.md2pfact_pdb_edit = QLineEdit()
        self.md2pfact_pdb_browse = QPushButton("Browse...")
        self.md2pfact_pdb_browse.clicked.connect(lambda: self._browse_file(self.md2pfact_pdb_edit, "PDB File", "PDB Files (*.pdb);;All Files (*.*)"))
        hb_pdb = QHBoxLayout()
        hb_pdb.addWidget(self.md2pfact_pdb_edit)
        hb_pdb.addWidget(self.md2pfact_pdb_browse)
        form_layout.addRow("PDB File (--pdb):", hb_pdb)

        self.md2pfact_dcd_edit = QLineEdit()
        self.md2pfact_dcd_browse = QPushButton("Browse...")
        self.md2pfact_dcd_browse.clicked.connect(lambda: self._browse_file(self.md2pfact_dcd_edit, "DCD File", "DCD Files (*.dcd);;All Files (*.*)"))
        hb_dcd = QHBoxLayout()
        hb_dcd.addWidget(self.md2pfact_dcd_edit)
        hb_dcd.addWidget(self.md2pfact_dcd_browse)
        form_layout.addRow("DCD File (--dcd):", hb_dcd)

        self.md2pfact_bc_spin = QDoubleSpinBox()
        self.md2pfact_bc_spin.setValue(0.35)
        form_layout.addRow("Beta_c (--bc):", self.md2pfact_bc_spin)

        self.md2pfact_bh_spin = QDoubleSpinBox()
        self.md2pfact_bh_spin.setValue(2.00)
        form_layout.addRow("Beta_h (--bh):", self.md2pfact_bh_spin)

        self.md2pfact_step_spin = QSpinBox()
        self.md2pfact_step_spin.setRange(1, 100000)
        self.md2pfact_step_spin.setValue(100)
        form_layout.addRow("Step (--step):", self.md2pfact_step_spin)

        self.md2pfact_out_edit = QLineEdit("md_pfact_results")
        form_layout.addRow("Output Prefix (--out):", self.md2pfact_out_edit)

        layout.addLayout(form_layout)
        run_button = QPushButton("Calculate Pfactors from MD")
        run_button.setObjectName("run_button_md2pfact")
        run_button.clicked.connect(self._run_md2pfact)
        layout.addWidget(run_button)

        self.md_plot_label = QLabel("Plot will appear here after successful run.")
        self.md_plot_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.md_plot_label.setMinimumSize(300, 200)
        layout.addWidget(self.md_plot_label, 1)

        layout.addStretch(0)
        self.tab_widget.addTab(tab, "MD to Pfact")

    def _create_pfact2dpred_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form_layout = QFormLayout()

        self.pfact2dpred_pfact_edit = QLineEdit()
        self.pfact2dpred_pfact_browse = QPushButton("Browse...")
        self.pfact2dpred_pfact_browse.clicked.connect(lambda: self._browse_file(self.pfact2dpred_pfact_edit, "Pfact File", "Pfact Files (*.pfact *.txt);;All Files (*.*)"))
        hb_pfact = QHBoxLayout()
        hb_pfact.addWidget(self.pfact2dpred_pfact_edit)
        hb_pfact.addWidget(self.pfact2dpred_pfact_browse)
        form_layout.addRow("Pfact File (--pfact):", hb_pfact)

        self.pfact2dpred_ass_edit = QLineEdit()
        self.pfact2dpred_ass_browse = QPushButton("Browse...")
        self.pfact2dpred_ass_browse.clicked.connect(lambda: self._browse_file(self.pfact2dpred_ass_edit, "Assignments File", "List Files (*.ass *.list *.txt);;All Files (*.*)"))
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.pfact2dpred_ass_edit)
        hb_ass.addWidget(self.pfact2dpred_ass_browse)
        form_layout.addRow("Assignments File (--ass):", hb_ass)

        self.pfact2dpred_times_edit = QLineEdit()
        self.pfact2dpred_times_browse = QPushButton("Browse...")
        self.pfact2dpred_times_browse.clicked.connect(lambda: self._browse_file(self.pfact2dpred_times_edit, "Times File", "Times Files (*.times *.txt);;All Files (*.*)"))
        hb_times = QHBoxLayout()
        hb_times.addWidget(self.pfact2dpred_times_edit)
        hb_times.addWidget(self.pfact2dpred_times_browse)
        form_layout.addRow("Times File (--times):", hb_times)

        self.pfact2dpred_seq_edit = QLineEdit()
        self.pfact2dpred_seq_browse = QPushButton("Browse...")
        self.pfact2dpred_seq_browse.clicked.connect(lambda: self._browse_file(self.pfact2dpred_seq_edit, "Sequence File", "Sequence Files (*.seq *.fasta *.txt);;All Files (*.*)"))
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.pfact2dpred_seq_edit)
        hb_seq.addWidget(self.pfact2dpred_seq_browse)
        form_layout.addRow("Sequence File (--seq):", hb_seq)

        self.pfact2dpred_temp_spin = QDoubleSpinBox()
        self.pfact2dpred_temp_spin.setRange(0, 500)
        self.pfact2dpred_temp_spin.setValue(300)
        form_layout.addRow("Temperature (--temp, K):", self.pfact2dpred_temp_spin)

        self.pfact2dpred_ph_spin = QDoubleSpinBox()
        self.pfact2dpred_ph_spin.setRange(0, 14)
        self.pfact2dpred_ph_spin.setValue(7.0)
        form_layout.addRow("pH (--pH):", self.pfact2dpred_ph_spin)

        self.pfact2dpred_nrep_spin = QSpinBox()
        self.pfact2dpred_nrep_spin.setRange(1, 100)
        self.pfact2dpred_nrep_spin.setValue(1)
        form_layout.addRow("Num Replicates (--nrep):", self.pfact2dpred_nrep_spin)

        self.pfact2dpred_eps_spin = QDoubleSpinBox()
        self.pfact2dpred_eps_spin.setRange(0, 1)
        self.pfact2dpred_eps_spin.setDecimals(4)
        self.pfact2dpred_eps_spin.setValue(0.0)
        form_layout.addRow("Epsilon (--eps):", self.pfact2dpred_eps_spin)

        self.pfact2dpred_out_edit = QLineEdit("dpred_out")
        form_layout.addRow("Output File Prefix (--out):", self.pfact2dpred_out_edit)

        layout.addLayout(form_layout)
        run_button = QPushButton("Predict D-uptake")
        run_button.setObjectName("run_button_pfact2dpred")
        run_button.clicked.connect(self._run_pfact2dpred)
        layout.addWidget(run_button)
        layout.addStretch()
        self.tab_widget.addTab(tab, "Pfact to Dpred")

    def _create_isotopes_tab(self):
        tab = QWidget()
        main_isotopes_layout = QVBoxLayout(tab)
        hisotope_group = QWidget()
        hisotope_layout = QVBoxLayout(hisotope_group)
        hisotope_layout.addWidget(QLabel("<b>Fully Protonated Envelope (Hisotope.py)</b>"))
        hisotope_form = QFormLayout()
        self.hisotope_seq_edit = QLineEdit("SAMPLE")
        hisotope_form.addRow("Sequence (--seq):", self.hisotope_seq_edit)
        self.hisotope_z_spin = QSpinBox()
        self.hisotope_z_spin.setRange(1, 10)
        self.hisotope_z_spin.setValue(3)
        hisotope_form.addRow("Charge State (--z):", self.hisotope_z_spin)
        hisotope_layout.addLayout(hisotope_form)
        run_hisotope_button = QPushButton("Calculate Fully Protonated Envelope")
        run_hisotope_button.setObjectName("run_button_hisotope")
        run_hisotope_button.clicked.connect(self._run_hisotope)
        hisotope_layout.addWidget(run_hisotope_button)
        main_isotopes_layout.addWidget(hisotope_group)
        isenv_group = QWidget()
        isenv_layout = QVBoxLayout(isenv_group)
        isenv_layout.addWidget(QLabel("<b>Time-Dependent Isotopic Envelope (isotopic_envelope.py)</b>"))
        isenv_form = QFormLayout()
        self.isenv_mode_combo = QComboBox()
        self.isenv_mode_combo.addItems(["Predict (p)", "Compare (c)"])
        isenv_form.addRow("Mode (--mode):", self.isenv_mode_combo)
        self.isenv_ass_edit = QLineEdit()
        self.isenv_ass_browse = QPushButton("Browse...")
        self.isenv_ass_browse.clicked.connect(lambda: self._browse_file(self.isenv_ass_edit, "Assignments File", "List Files (*.ass *.list *.txt);;All Files (*.*)"))
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.isenv_ass_edit)
        hb_ass.addWidget(self.isenv_ass_browse)
        isenv_form.addRow("Assignments File (--ass):", hb_ass)
        self.isenv_seq_edit = QLineEdit()
        self.isenv_seq_browse = QPushButton("Browse...")
        self.isenv_seq_browse.clicked.connect(lambda: self._browse_file(self.isenv_seq_edit, "Sequence File", "Sequence Files (*.seq *.fasta *.txt);;All Files (*.*)"))
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.isenv_seq_edit)
        hb_seq.addWidget(self.isenv_seq_browse)
        isenv_form.addRow("Sequence File (--seq):", hb_seq)
        self.isenv_pfact_edit = QLineEdit()
        self.isenv_pfact_browse = QPushButton("Browse...")
        self.isenv_pfact_browse.clicked.connect(lambda: self._browse_file(self.isenv_pfact_edit, "Pfact File", "Pfact Files (*.pfact *.txt);;All Files (*.*)"))
        hb_pfact = QHBoxLayout()
        hb_pfact.addWidget(self.isenv_pfact_edit)
        hb_pfact.addWidget(self.isenv_pfact_browse)
        isenv_form.addRow("Pfact File (--pfact):", hb_pfact)
        self.isenv_times_edit = QLineEdit()
        self.isenv_times_browse = QPushButton("Browse...")
        self.isenv_times_browse.clicked.connect(lambda: self._browse_file(self.isenv_times_edit, "Times File", "Times Files (*.times *.txt);;All Files (*.*)"))
        hb_times = QHBoxLayout()
        hb_times.addWidget(self.isenv_times_edit)
        hb_times.addWidget(self.isenv_times_browse)
        isenv_form.addRow("Times File (--times):", hb_times)
        self.isenv_T_label_spin = QDoubleSpinBox()
        self.isenv_T_label_spin.setValue(300)
        isenv_form.addRow("Labeling Temp (--T_label, K):", self.isenv_T_label_spin)
        self.isenv_pH_label_spin = QDoubleSpinBox()
        self.isenv_pH_label_spin.setValue(7.0)
        isenv_form.addRow("Labeling pH (--pH_label):", self.isenv_pH_label_spin)
        self.isenv_pep_spin = QSpinBox()
        self.isenv_pep_spin.setRange(1, 10000)
        self.isenv_pep_spin.setValue(1)
        isenv_form.addRow("Peptide Index (--pep):", self.isenv_pep_spin)
        self.isenv_z_spin = QSpinBox()
        self.isenv_z_spin.setRange(1, 10)
        self.isenv_z_spin.setValue(3)
        isenv_form.addRow("Charge State (--z):", self.isenv_z_spin)
        self.isenv_prefix_edit = QLineEdit("isotope_env_results")
        isenv_form.addRow("Output Prefix (--prefix):", self.isenv_prefix_edit)
        self.isenv_T_quench_label = QLabel("Quench Temp (--T_quench, K):")
        self.isenv_T_quench_spin = QDoubleSpinBox()
        self.isenv_T_quench_spin.setValue(277)
        self.isenv_pH_quench_label = QLabel("Quench pH (--pH_quench):")
        self.isenv_pH_quench_spin = QDoubleSpinBox()
        self.isenv_pH_quench_spin.setValue(2.5)
        isenv_form.addRow(self.isenv_T_quench_label, self.isenv_T_quench_spin)
        isenv_form.addRow(self.isenv_pH_quench_label, self.isenv_pH_quench_spin)
        def _toggle_compare_fields(index):
            is_compare = self.isenv_mode_combo.currentText().startswith("Compare")
            self.isenv_T_quench_label.setVisible(is_compare)
            self.isenv_T_quench_spin.setVisible(is_compare)
            self.isenv_pH_quench_label.setVisible(is_compare)
            self.isenv_pH_quench_spin.setVisible(is_compare)
        self.isenv_mode_combo.currentIndexChanged.connect(_toggle_compare_fields)
        _toggle_compare_fields(0)
        isenv_layout.addLayout(isenv_form)
        run_isenv_button = QPushButton("Calculate/Compare Envelopes")
        run_isenv_button.setObjectName("run_button_isenv")
        run_isenv_button.clicked.connect(self._run_isotopic_envelope)
        isenv_layout.addWidget(run_isenv_button)
        main_isotopes_layout.addWidget(isenv_group)
        main_isotopes_layout.addStretch()
        self.tab_widget.addTab(tab, "Isotopic Envelopes")

    def _create_utilities_tab(self):
        utilities_main_tab = QWidget()
        util_tab_widget = QTabWidget(utilities_main_tab)
        main_layout = QVBoxLayout(utilities_main_tab)
        main_layout.addWidget(util_tab_widget)
        util_tab_widget.addTab(self._create_dnyx_tab(), "Process DynamX")
        util_tab_widget.addTab(self._create_cv_tab(), "Cross Validation")
        util_tab_widget.addTab(self._create_desc_stats_tab(), "Descriptive Statistics")
        util_tab_widget.addTab(self._create_clustering_tab(), "Clustering")
        util_tab_widget.addTab(self._create_generate_tab(), "Generate")
        self.tab_widget.addTab(utilities_main_tab, "Utilities")

    def _create_generate_tab(self):
        gen_tab = QWidget()
        layout = QVBoxLayout(gen_tab)
        form_layout = QFormLayout()
        self.gen_length_input = QSpinBox()
        self.gen_length_input.setRange(10, 10000)
        self.gen_length_input.setValue(100)
        form_layout.addRow("Protein Sequence Length:", self.gen_length_input)
        self.gen_seed_input = QLineEdit()
        self.gen_seed_input.setPlaceholderText("Leave blank for random seed")
        form_layout.addRow("Random Seed (optional):", self.gen_seed_input)
        self.gen_radio_group = QGroupBox("Peptide Generation Mode")
        radio_layout = QHBoxLayout()
        self.gen_radio_random = QRadioButton("Random Peptides")
        self.gen_radio_dipeptide = QRadioButton("Overlapping Dipeptides")
        self.gen_radio_both = QRadioButton("Both")
        self.gen_radio_random.setChecked(True)
        radio_layout.addWidget(self.gen_radio_random)
        radio_layout.addWidget(self.gen_radio_dipeptide)
        radio_layout.addWidget(self.gen_radio_both)
        self.gen_radio_group.setLayout(radio_layout)
        form_layout.addRow(self.gen_radio_group)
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
        self.gen_num_peptides_input = QSpinBox()
        self.gen_num_peptides_input.setRange(1, 1000)
        self.gen_num_peptides_input.setValue(100)
        random_pep_layout.addRow("Number of Peptides:", self.gen_num_peptides_input)
        form_layout.addRow(self.random_pep_options_widget)
        self.gen_radio_random.toggled.connect(self.random_pep_options_widget.setVisible)
        self.gen_radio_both.toggled.connect(self.random_pep_options_widget.setVisible)
        self.gen_radio_dipeptide.toggled.connect(lambda checked: self.random_pep_options_widget.setHidden(checked))
        layout.addLayout(form_layout)
        generate_btn = QPushButton("Generate Dataset")
        generate_btn.setObjectName("run_button_generate_data")
        generate_btn.clicked.connect(self._run_generate_dataset)
        layout.addWidget(generate_btn)
        layout.addStretch()
        return gen_tab
        
    def _create_dnyx_tab(self):
        dnyx_tab = QWidget()
        dnyx_layout = QVBoxLayout(dnyx_tab)
        dnyx_form = QFormLayout()
        self.dnyx_csv_edit = QLineEdit()
        self.dnyx_csv_browse = QPushButton("Browse...")
        self.dnyx_csv_browse.clicked.connect(lambda: self._browse_file(self.dnyx_csv_edit, "DynamX CSV File", "CSV Files (*.csv);;All Files (*.*)"))
        hb_csv = QHBoxLayout()
        hb_csv.addWidget(self.dnyx_csv_edit)
        hb_csv.addWidget(self.dnyx_csv_browse)
        dnyx_form.addRow("DynamX .csv File:", hb_csv)
        self.dnyx_norm_method_combo = QComboBox()
        self.dnyx_norm_method_combo.addItems(["1: Theoretical MaxUptake", "2: Fully Deuterated Sample"])
        dnyx_form.addRow("Normalization Method:", self.dnyx_norm_method_combo)
        self.dnyx_d2o_perc_label = QLabel("D2O Percentage (0-100):")
        self.dnyx_d2o_perc_spin = QSpinBox()
        self.dnyx_d2o_perc_spin.setRange(0, 100)
        self.dnyx_d2o_perc_spin.setValue(90)
        dnyx_form.addRow(self.dnyx_d2o_perc_label, self.dnyx_d2o_perc_spin)
        def _toggle_d2o_perc(index):
            self.dnyx_d2o_perc_label.setVisible(index == 0)
            self.dnyx_d2o_perc_spin.setVisible(index == 0)
        self.dnyx_norm_method_combo.currentIndexChanged.connect(_toggle_d2o_perc)
        _toggle_d2o_perc(0)
        dnyx_layout.addLayout(dnyx_form)
        run_dnyx_button = QPushButton("Process DynamX File")
        run_dnyx_button.setObjectName("run_button_dnyx")
        run_dnyx_button.clicked.connect(self._run_process_dnyx)
        dnyx_layout.addWidget(run_dnyx_button)
        dnyx_layout.addStretch()
        return dnyx_tab

    def _create_cv_tab(self):
        cv_tab = QWidget()
        cv_layout = QVBoxLayout(cv_tab)
        cv_form = QFormLayout()
        self.cv_dexp_edit = QLineEdit()
        self.cv_dexp_browse = QPushButton("Browse...")
        self.cv_dexp_browse.clicked.connect(lambda: self._browse_file(self.cv_dexp_edit, "Dexp File", "Data Files (*.dexp *.txt *.dat);;All Files (*.*)"))
        hb_cv_dexp = QHBoxLayout()
        hb_cv_dexp.addWidget(self.cv_dexp_edit)
        hb_cv_dexp.addWidget(self.cv_dexp_browse)
        cv_form.addRow("Dexp File (--dexp):", hb_cv_dexp)
        self.cv_ass_edit = QLineEdit()
        self.cv_ass_browse = QPushButton("Browse...")
        self.cv_ass_browse.clicked.connect(lambda: self._browse_file(self.cv_ass_edit, "Assignments File", "List Files (*.ass *.list *.txt);;All Files (*.*)"))
        hb_cv_ass = QHBoxLayout()
        hb_cv_ass.addWidget(self.cv_ass_edit)
        hb_cv_ass.addWidget(self.cv_ass_browse)
        cv_form.addRow("Assignments File (--ass):", hb_cv_ass)
        self.cv_seq_edit = QLineEdit()
        self.cv_seq_browse = QPushButton("Browse...")
        self.cv_seq_browse.clicked.connect(lambda: self._browse_file(self.cv_seq_edit, "Sequence File", "Sequence Files (*.seq *.fasta *.txt);;All Files (*.*)"))
        hb_cv_seq = QHBoxLayout()
        hb_cv_seq.addWidget(self.cv_seq_edit)
        hb_cv_seq.addWidget(self.cv_seq_browse)
        cv_form.addRow("Sequence File (--seq):", hb_cv_seq)
        self.cv_temp_spin = QDoubleSpinBox()
        self.cv_temp_spin.setRange(0, 500)
        self.cv_temp_spin.setValue(300)
        cv_form.addRow("Temperature (--temp, K):", self.cv_temp_spin)
        self.cv_ph_spin = QDoubleSpinBox()
        self.cv_ph_spin.setRange(0, 14)
        self.cv_ph_spin.setValue(7.0)
        cv_form.addRow("pH (--pH):", self.cv_ph_spin)
        cv_layout.addLayout(cv_form)
        run_cv_button = QPushButton("Run Cross Validation")
        run_cv_button.setObjectName("run_button_cv")
        run_cv_button.clicked.connect(self._run_cross_validation)
        cv_layout.addWidget(run_cv_button)
        cv_layout.addStretch()
        return cv_tab

    def _create_desc_stats_tab(self):
        desc_stats_tab = QWidget()
        desc_stats_layout = QVBoxLayout(desc_stats_tab)
        desc_stats_form = QFormLayout()
        self.desc_stats_res_edit = QLineEdit("pfact_out")
        desc_stats_form.addRow("Results Prefix (--res):", self.desc_stats_res_edit)
        self.desc_stats_top_spin = QSpinBox()
        self.desc_stats_top_spin.setRange(1, 100)
        self.desc_stats_top_spin.setValue(50)
        desc_stats_form.addRow("Top % (--top):", self.desc_stats_top_spin)
        desc_stats_layout.addLayout(desc_stats_form)
        run_desc_stats_button = QPushButton("Calculate Descriptive Statistics")
        run_desc_stats_button.setObjectName("run_button_desc_stats")
        run_desc_stats_button.clicked.connect(self._run_descriptive_stats)
        desc_stats_layout.addWidget(run_desc_stats_button)
        desc_stats_layout.addStretch()
        return desc_stats_tab
        
    def _create_clustering_tab(self):
        cluster_tab = QWidget()
        cluster_layout = QVBoxLayout(cluster_tab)
        cluster_form = QFormLayout()
        self.cluster_ass_edit = QLineEdit()
        self.cluster_ass_browse = QPushButton("Browse...")
        self.cluster_ass_browse.clicked.connect(lambda: self._browse_file(
            self.cluster_ass_edit, "Assignments File", "Assignment Files (*.ass *.list);;All Files (*.*)"
        ))
        hb_cluster_ass = QHBoxLayout()
        hb_cluster_ass.addWidget(self.cluster_ass_edit)
        hb_cluster_ass.addWidget(self.cluster_ass_browse)
        cluster_form.addRow("Assignments File (--ass):", hb_cluster_ass)
        self.cluster_all_sp_edit = QLineEdit()
        self.cluster_all_sp_browse = QPushButton("Browse...")
        self.cluster_all_sp_browse.clicked.connect(lambda: self._browse_file(
            self.cluster_all_sp_edit, "all.sp Data File (Optional)", "SP Files (*.sp);;Data Files (*.dat *.txt);;All Files (*.*)"
        ))
        hb_cluster_all_sp = QHBoxLayout()
        hb_cluster_all_sp.addWidget(self.cluster_all_sp_edit)
        hb_cluster_all_sp.addWidget(self.cluster_all_sp_browse)
        cluster_form.addRow("all.sp Data File (--all_sp):", hb_cluster_all_sp)
        cluster_layout.addLayout(cluster_form)
        run_cluster_button = QPushButton("Run Clustering (requires R & mclust)")
        run_cluster_button.setObjectName("run_button_clustering")
        run_cluster_button.clicked.connect(self._run_clustering)
        cluster_layout.addWidget(run_cluster_button)
        cluster_layout.addStretch()
        return cluster_tab

    # --- "Run" Methods (Slots for Button Clicks) ---
    def _run_expfact_fitting(self):
        args = []
        if not all([self.expfact_dexp_edit.text(), self.expfact_ass_edit.text(), self.expfact_seq_edit.text()]):
            QMessageBox.warning(self, "Input Error", "Dexp, Assignments, and Sequence files are required.")
            return
        if not self.expfact_out_edit.text():
            QMessageBox.warning(self, "Input Error", "Output file prefix is required.")
            return

        args.extend(["--dexp", self.expfact_dexp_edit.text()])
        args.extend(["--ass", self.expfact_ass_edit.text()])
        args.extend(["--seq", self.expfact_seq_edit.text()])
        if self.expfact_pfact_cb.isChecked() and self.expfact_pfact_edit.text():
            args.extend(["--pfact", self.expfact_pfact_edit.text()])
        args.extend(["--temp", str(self.expfact_temp_spin.value())])
        args.extend(["--pH", str(self.expfact_ph_spin.value())])
        args.extend(["--harm", str(self.expfact_penalty_spin.value())])
        if self.expfact_rand_cb.isChecked():
            args.extend(["--rand", str(self.expfact_rand_spin.value())])
        args.extend(["--rep", str(self.expfact_rep_spin.value())])
        args.extend(["--ncores", str(self.expfact_ncores_spin.value())])
        args.extend(["--out", self.expfact_out_edit.text()])
        
        if self.scipy_radio.isChecked():
            args.extend(["--tol", f"{self.expfact_tol_spin.value():.1e}"])
        
        elif self.torch_radio.isChecked():
            args.append("--torch")
            if self.torch_force_cpu_cb.isChecked():
                args.append("--force-cpu")

            torch_opts = {
                "n_outer": self.torch_n_outer_spin.value(),
                "L": self.torch_L_spin.value(),
                "lr": self.torch_lr_spin.value(),
                "gamma": self.torch_gamma_spin.value(),
                "eta": self.torch_eta_spin.value(),
                "grad_clip_value": self.torch_clip_spin.value()
            }
            args.extend(["--torch_opts", json.dumps(torch_opts)])

        self._run_script("exPfact.py", args)

    def _display_md_plot(self, image_path):
        pixmap = QPixmap(image_path)
        if not pixmap.isNull():
            scaled_pixmap = pixmap.scaled(self.md_plot_label.size(),
                                          Qt.AspectRatioMode.KeepAspectRatio,
                                          Qt.TransformationMode.SmoothTransformation)
            self.md_plot_label.setPixmap(scaled_pixmap)

    def _run_md2pfact(self):
        args = ["--pdb", self.md2pfact_pdb_edit.text(), "--dcd", self.md2pfact_dcd_edit.text(), "--out", self.md2pfact_out_edit.text(), "--bc", str(self.md2pfact_bc_spin.value()), "--bh", str(self.md2pfact_bh_spin.value()), "--step", str(self.md2pfact_step_spin.value())]
        self.md_plot_label.setText("Plot will appear here after successful run.")
        self.md_plot_label.setPixmap(QPixmap())
        self._run_script("MD2Pfact.py", args)

    def _run_pfact2dpred(self):
        args = ["--pfact", self.pfact2dpred_pfact_edit.text(), "--ass", self.pfact2dpred_ass_edit.text(), "--times", self.pfact2dpred_times_edit.text(), "--seq", self.pfact2dpred_seq_edit.text(), "--out", self.pfact2dpred_out_edit.text(), "--temp", str(self.pfact2dpred_temp_spin.value()), "--pH", str(self.pfact2dpred_ph_spin.value()), "--nrep", str(self.pfact2dpred_nrep_spin.value()), "--eps", str(self.pfact2dpred_eps_spin.value())]
        self._run_script("pfact2dpred.py", args)

    def _run_hisotope(self):
        args = ["--seq", self.hisotope_seq_edit.text(), "--z", str(self.hisotope_z_spin.value())]
        self._run_script("Hisotope.py", args)

    def _run_isotopic_envelope(self):
        args = []
        mode = "p" if self.isenv_mode_combo.currentText().startswith("Predict") else "c"
        args.extend(["--mode", mode, "--ass", self.isenv_ass_edit.text(), "--seq", self.isenv_seq_edit.text(), "--pfact", self.isenv_pfact_edit.text(), "--times", self.isenv_times_edit.text(), "--prefix", self.isenv_prefix_edit.text(), "--T_label", str(self.isenv_T_label_spin.value()), "--pH_label", str(self.isenv_pH_label_spin.value()), "--pep", str(self.isenv_pep_spin.value()), "--z", str(self.isenv_z_spin.value())])
        if mode == 'c':
            args.extend(["--T_quench", str(self.isenv_T_quench_spin.value()), "--pH_quench", str(self.isenv_pH_quench_spin.value())])
        self._run_script("isotopic_envelope.py", args)
        
    def _run_generate_dataset(self):
        args = ["--length", str(self.gen_length_input.value())]
        if self.gen_seed_input.text():
            args.extend(["--seed", self.gen_seed_input.text()])
        mode = 'random' if self.gen_radio_random.isChecked() else 'dipeptide' if self.gen_radio_dipeptide.isChecked() else 'both'
        args.extend(["--mode", mode])
        if mode in ['random', 'both']:
            args.extend(["--min_len", str(self.gen_min_len_input.value()), "--max_len", str(self.gen_max_len_input.value()), "--num_pep", str(self.gen_num_peptides_input.value())])
        self._run_script("generate_dataset.py", args)

    def _run_process_dnyx(self):
        args = [self.dnyx_csv_edit.text(), "--norm_method", self.dnyx_norm_method_combo.currentText().split(':')[0]]
        if self.dnyx_norm_method_combo.currentIndex() == 0:
            args.extend(["--d2o_perc", str(self.dnyx_d2o_perc_spin.value())])
        self._run_script("process_DnXcluster.py", args)

    def _run_cross_validation(self):
        args = ["--dexp", self.cv_dexp_edit.text(), "--ass", self.cv_ass_edit.text(), "--seq", self.cv_seq_edit.text(), "--temp", str(self.cv_temp_spin.value()), "--pH", str(self.cv_ph_spin.value())]
        self._run_script("cross_validation.py", args)

    def _run_descriptive_stats(self):
        args = ["--res", self.desc_stats_res_edit.text(), "--top", str(self.desc_stats_top_spin.value())]
        self._run_script("descriptive_statistics.py", args)

    def _run_clustering(self):
        args = ["--ass", self.cluster_ass_edit.text()]
        if self.cluster_all_sp_edit.text():
            args.extend(["--all_sp", self.cluster_all_sp_edit.text()])
        self._run_script("clustering.py", args)

if __name__ == '__main__':
    app = QApplication(sys.argv)
    main_win = ExPfactGUI()
    main_win.show()
    sys.exit(app.exec())
