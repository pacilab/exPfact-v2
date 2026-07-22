"""
ExPfact Suite GUI - Pfact to Dpred Tab

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the user interface for the 'Pfact to Dpred' tab. It provides the
    necessary input fields to run the pfact2dpred.py script, which predicts
    deuterium uptake values based on a given set of protection factors.

Inputs:
    Pfact/assignments/times/sequence file paths and prediction parameters
    (e.g. temperature) entered in the tab's forms.

Outputs:
    Launches python/pfact2dpred.py as a subprocess via the main window's
    _run_script().
"""
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLineEdit,
    QPushButton, QSpinBox, QDoubleSpinBox, QRadioButton, QCheckBox, QScrollArea
)

class Pfact2DpredTab(QWidget):
    """
    A QWidget that provides the UI for predicting D-uptake from Pfact files.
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
        form_layout = QFormLayout()

        self.pfact2dpred_pfact_edit = QLineEdit()
        hb_pfact = QHBoxLayout()
        hb_pfact.addWidget(self.pfact2dpred_pfact_edit)
        hb_pfact.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.pfact2dpred_pfact_edit, "Pfact File")))
        form_layout.addRow("Pfact File (--pfact):", hb_pfact)

        self.pfact2dpred_ass_edit = QLineEdit()
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.pfact2dpred_ass_edit)
        hb_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.pfact2dpred_ass_edit, "Assignments File")))
        form_layout.addRow("Assignments File (--ass):", hb_ass)

        self.pfact2dpred_times_edit = QLineEdit()
        hb_times = QHBoxLayout()
        hb_times.addWidget(self.pfact2dpred_times_edit)
        hb_times.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.pfact2dpred_times_edit, "Times File")))
        form_layout.addRow("Times File (--times):", hb_times)

        self.pfact2dpred_seq_edit = QLineEdit()
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.pfact2dpred_seq_edit)
        hb_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.pfact2dpred_seq_edit, "Sequence File")))
        form_layout.addRow("Sequence File (--seq):", hb_seq)

        self.pfact2dpred_temp_spin = QDoubleSpinBox()
        self.pfact2dpred_temp_spin.setRange(0, 500)
        self.pfact2dpred_temp_spin.setValue(300)
        form_layout.addRow("Temperature (--temp, K):", self.pfact2dpred_temp_spin)

        self.pfact2dpred_ph_spin = QDoubleSpinBox()
        self.pfact2dpred_ph_spin.setRange(0, 14)
        self.pfact2dpred_ph_spin.setValue(7.0)
        self.pfact2dpred_ph_spin.setToolTip(
            "Used as-is -- no D2O/pD correction applied internally. "
            "If your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), "
            "apply it before entering this value."
        )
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

        # N-terminal exclusion radio buttons
        self.pfact2dpred_n_term_exclude_1_radio = QRadioButton("Exclude 1st amino acid (standard)")
        self.pfact2dpred_n_term_exclude_2_radio = QRadioButton("Exclude 1st and 2nd amino acids")
        self.pfact2dpred_n_term_exclude_1_radio.setChecked(True)  # Default to 1

        n_term_layout = QVBoxLayout()
        n_term_layout.addWidget(self.pfact2dpred_n_term_exclude_1_radio)
        n_term_layout.addWidget(self.pfact2dpred_n_term_exclude_2_radio)
        form_layout.addRow("N-terminal Exclusion (--n-term-exclude):", n_term_layout)

        # Absolute mode checkbox
        self.pfact2dpred_absolute_checkbox = QCheckBox("Output absolute deuterium counts (default: normalized 0-1)")
        self.pfact2dpred_absolute_checkbox.setChecked(False)  # Default to normalized mode
        form_layout.addRow("Output Mode (--absolute):", self.pfact2dpred_absolute_checkbox)

        main_layout.addLayout(form_layout)

        run_button = QPushButton("Predict D-uptake")
        run_button.setObjectName("run_button_pfact2dpred")
        run_button.clicked.connect(self._run_pfact2dpred)
        main_layout.addWidget(run_button)
        main_layout.addStretch()
        scroll.setWidget(content)
        outer.addWidget(scroll)

    def _run_pfact2dpred(self):
        """Gathers settings and tells the main window to run the script."""
        # Determine n_term_exclude value from radio buttons
        n_term_exclude = 1 if self.pfact2dpred_n_term_exclude_1_radio.isChecked() else 2

        args = [
            "--pfact", self.pfact2dpred_pfact_edit.text(),
            "--ass", self.pfact2dpred_ass_edit.text(),
            "--times", self.pfact2dpred_times_edit.text(),
            "--seq", self.pfact2dpred_seq_edit.text(),
            "--out", self.pfact2dpred_out_edit.text(),
            "--temp", str(self.pfact2dpred_temp_spin.value()),
            "--pH", str(self.pfact2dpred_ph_spin.value()),
            "--nrep", str(self.pfact2dpred_nrep_spin.value()),
            "--eps", str(self.pfact2dpred_eps_spin.value()),
            "--n-term-exclude", str(n_term_exclude)
        ]

        # Add --absolute flag if checkbox is checked
        if self.pfact2dpred_absolute_checkbox.isChecked():
            args.append("--absolute")

        self.main_window._run_script("pfact2dpred.py", args)