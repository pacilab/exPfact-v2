"""
ExPfact Suite GUI - Isotopic Envelopes Tab

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the user interface for the 'Isotopic Envelopes' tab. It provides
    controls for two related scripts:
    1. Hisotope.py: For calculating the fully protonated isotopic envelope.
    2. isotopic_envelope.py: For predicting or comparing time-dependent
       isotopic envelopes.

Inputs:
    Sequence, charge state, and other parameters entered in the tab's forms.

Outputs:
    Launches the corresponding python/ script as a subprocess via the main
    window's _run_script().
"""
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLineEdit,
    QPushButton, QSpinBox, QDoubleSpinBox, QGroupBox, QComboBox, QLabel,
    QScrollArea
)

class IsotopesTab(QWidget):
    """
    A QWidget that provides the UI for isotopic envelope calculations.
    """
    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self._setup_ui()

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)

        content = QWidget()
        main_layout = QVBoxLayout(content)

        hisotope_group = self._create_hisotope_group()
        isenv_group = self._create_isenv_group()

        main_layout.addWidget(hisotope_group)
        main_layout.addWidget(isenv_group)
        main_layout.addStretch()

        scroll.setWidget(content)
        outer.addWidget(scroll)

    def _create_hisotope_group(self):
        """Creates the group box for the Hisotope.py script."""
        group = QGroupBox("Fully Protonated Envelope (Hisotope.py)")
        layout = QVBoxLayout(group)
        form = QFormLayout()

        self.hisotope_seq_edit = QLineEdit("SAMPLE")
        form.addRow("Sequence (--seq):", self.hisotope_seq_edit)

        self.hisotope_z_spin = QSpinBox()
        self.hisotope_z_spin.setRange(1, 10)
        self.hisotope_z_spin.setValue(3)
        form.addRow("Charge State (--z):", self.hisotope_z_spin)

        layout.addLayout(form)
        run_button = QPushButton("Calculate")
        run_button.setObjectName("run_button_hisotope")
        run_button.clicked.connect(self._run_hisotope)
        layout.addWidget(run_button)
        return group

    def _create_isenv_group(self):
        """Creates the group box for the isotopic_envelope.py script."""
        group = QGroupBox("Time-Dependent Isotopic Envelope (isotopic_envelope.py)")
        layout = QVBoxLayout(group)
        form = QFormLayout()

        self.isenv_mode_combo = QComboBox()
        self.isenv_mode_combo.addItems(["Predict (p)", "Compare (c)"])
        form.addRow("Mode (--mode):", self.isenv_mode_combo)

        self.isenv_ass_edit = QLineEdit()
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.isenv_ass_edit)
        hb_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.isenv_ass_edit, "Assignments File")))
        form.addRow("Assignments File (--ass):", hb_ass)

        self.isenv_seq_edit = QLineEdit()
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.isenv_seq_edit)
        hb_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.isenv_seq_edit, "Sequence File")))
        form.addRow("Sequence File (--seq):", hb_seq)

        self.isenv_pfact_edit = QLineEdit()
        hb_pfact = QHBoxLayout()
        hb_pfact.addWidget(self.isenv_pfact_edit)
        hb_pfact.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.isenv_pfact_edit, "Pfact File")))
        form.addRow("Pfact File (--pfact):", hb_pfact)

        self.isenv_times_edit = QLineEdit()
        hb_times = QHBoxLayout()
        hb_times.addWidget(self.isenv_times_edit)
        hb_times.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.isenv_times_edit, "Times File")))
        form.addRow("Times File (--times):", hb_times)

        self.isenv_T_label_spin = QDoubleSpinBox()
        self.isenv_T_label_spin.setValue(300)
        form.addRow("Labeling Temp (--T_label, K):", self.isenv_T_label_spin)

        self.isenv_pH_label_spin = QDoubleSpinBox()
        self.isenv_pH_label_spin.setValue(7.0)
        self.isenv_pH_label_spin.setToolTip(
            "Used as-is -- no D2O/pD correction applied internally. "
            "If your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), "
            "apply it before entering this value."
        )
        form.addRow("Labeling pH (--pH_label):", self.isenv_pH_label_spin)

        self.isenv_pep_spin = QSpinBox()
        self.isenv_pep_spin.setRange(1, 10000)
        self.isenv_pep_spin.setValue(1)
        form.addRow("Peptide Index (--pep):", self.isenv_pep_spin)

        self.isenv_z_spin = QSpinBox()
        self.isenv_z_spin.setRange(1, 10)
        self.isenv_z_spin.setValue(3)
        form.addRow("Charge State (--z):", self.isenv_z_spin)

        self.isenv_prefix_edit = QLineEdit("isotope_env_results")
        form.addRow("Output Prefix (--prefix):", self.isenv_prefix_edit)

        self.isenv_T_quench_label = QLabel("Quench Temp (--T_quench, K):")
        self.isenv_T_quench_spin = QDoubleSpinBox()
        self.isenv_T_quench_spin.setValue(277)
        self.isenv_pH_quench_label = QLabel("Quench pH (--pH_quench):")
        self.isenv_pH_quench_spin = QDoubleSpinBox()
        self.isenv_pH_quench_spin.setValue(2.5)

        form.addRow(self.isenv_T_quench_label, self.isenv_T_quench_spin)
        form.addRow(self.isenv_pH_quench_label, self.isenv_pH_quench_spin)

        self.isenv_mode_combo.currentIndexChanged.connect(self._toggle_compare_fields)
        self._toggle_compare_fields(0) # Initial state

        layout.addLayout(form)
        run_isenv_button = QPushButton("Calculate/Compare Envelopes")
        run_isenv_button.setObjectName("run_button_isenv")
        run_isenv_button.clicked.connect(self._run_isotopic_envelope)
        layout.addWidget(run_isenv_button)
        return group

    def _toggle_compare_fields(self, index):
        """Shows or hides fields specific to the 'Compare' mode."""
        is_compare = "Compare" in self.isenv_mode_combo.currentText()
        self.isenv_T_quench_label.setVisible(is_compare)
        self.isenv_T_quench_spin.setVisible(is_compare)
        self.isenv_pH_quench_label.setVisible(is_compare)
        self.isenv_pH_quench_spin.setVisible(is_compare)

    def _run_hisotope(self):
        """Gathers settings and tells the main window to run Hisotope.py."""
        args = [
            "--seq", self.hisotope_seq_edit.text(),
            "--z", str(self.hisotope_z_spin.value())
        ]
        self.main_window._run_script("Hisotope.py", args)

    def _run_isotopic_envelope(self):
        """Gathers settings and tells the main window to run isotopic_envelope.py."""
        mode = "p" if self.isenv_mode_combo.currentText().startswith("Predict") else "c"
        args = [
            "--mode", mode,
            "--ass", self.isenv_ass_edit.text(),
            "--seq", self.isenv_seq_edit.text(),
            "--pfact", self.isenv_pfact_edit.text(),
            "--times", self.isenv_times_edit.text(),
            "--prefix", self.isenv_prefix_edit.text(),
            "--T_label", str(self.isenv_T_label_spin.value()),
            "--pH_label", str(self.isenv_pH_label_spin.value()),
            "--pep", str(self.isenv_pep_spin.value()),
            "--z", str(self.isenv_z_spin.value())
        ]
        if mode == 'c':
            args.extend([
                "--T_quench", str(self.isenv_T_quench_spin.value()),
                "--pH_quench", str(self.isenv_pH_quench_spin.value())
            ])
        self.main_window._run_script("isotopic_envelope.py", args)