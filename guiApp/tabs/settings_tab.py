"""
ExPfact Suite GUI - Settings Tab

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the user interface for the 'Settings' tab. It allows users to
    configure global application settings such as output directories,
    optimization bounds, and default parameters.

Inputs:
    User-entered settings values (paths, bounds, defaults) in the tab's forms.

Outputs:
    Persists settings via the settings_manager singleton (writes
    config/settings.json) and emits settingsChanged to notify other tabs.
"""

import os
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLineEdit,
    QPushButton, QDoubleSpinBox, QComboBox, QGroupBox, QMessageBox,
    QFileDialog, QLabel, QScrollArea
)
from PyQt6.QtCore import pyqtSignal, QTimer

from settings_manager import settings, DEFAULT_SETTINGS


class SettingsTab(QWidget):
    """
    A QWidget that provides the user interface for configuring application settings.
    """
    settingsChanged = pyqtSignal()

    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self._loading = False
        self._setup_ui()
        self._load_current_settings()
        self._connect_auto_save()

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)

        content = QWidget()
        main_layout = QVBoxLayout(content)

        # Paths Group
        paths_group = self._create_paths_group()
        main_layout.addWidget(paths_group)

        # Optimization Bounds Group
        bounds_group = self._create_bounds_group()
        main_layout.addWidget(bounds_group)

        # Default Parameters Group
        defaults_group = self._create_defaults_group()
        main_layout.addWidget(defaults_group)

        # Buttons
        buttons_layout = QHBoxLayout()
        buttons_layout.addStretch()

        self.reset_button = QPushButton("Reset to Defaults")
        self.reset_button.setMinimumWidth(150)
        self.reset_button.clicked.connect(self._reset_to_defaults)
        buttons_layout.addWidget(self.reset_button)

        buttons_layout.addStretch()
        main_layout.addLayout(buttons_layout)

        # Auto-save status label
        self._status_label = QLabel("")
        self._status_label.setStyleSheet("color: green; font-size: 9pt;")
        main_layout.addWidget(self._status_label)
        self._status_timer = QTimer(self)
        self._status_timer.setSingleShot(True)
        self._status_timer.timeout.connect(lambda: self._status_label.setText(""))

        main_layout.addStretch()

        scroll.setWidget(content)
        outer.addWidget(scroll)

    def _create_paths_group(self):
        """Creates the 'Output Paths' group box."""
        group = QGroupBox("Output Paths")
        form = QFormLayout(group)

        # Results directory
        self.results_dir_edit = QLineEdit()
        self.results_dir_edit.setPlaceholderText("results")
        hb_results = QHBoxLayout()
        hb_results.addWidget(self.results_dir_edit)
        browse_results_btn = QPushButton("Browse...")
        browse_results_btn.clicked.connect(self._browse_results_dir)
        hb_results.addWidget(browse_results_btn)
        form.addRow("Results Directory:", hb_results)

        # Logs directory
        self.logs_dir_edit = QLineEdit()
        self.logs_dir_edit.setPlaceholderText("logs")
        hb_logs = QHBoxLayout()
        hb_logs.addWidget(self.logs_dir_edit)
        browse_logs_btn = QPushButton("Browse...")
        browse_logs_btn.clicked.connect(self._browse_logs_dir)
        hb_logs.addWidget(browse_logs_btn)
        form.addRow("Logs Directory:", hb_logs)

        # Info label
        info_label = QLabel(
            "Paths can be relative (to project root) or absolute.\n"
            "Directories will be created automatically if they don't exist."
        )
        info_label.setStyleSheet("font-style: italic; color: gray; font-size: 9pt;")
        form.addRow("", info_label)

        return group

    def _create_bounds_group(self):
        """Creates the 'Optimization Bounds' group box."""
        group = QGroupBox("ln(P) Bounds")
        form = QFormLayout(group)

        # Lower bound
        self.lower_bound_spin = QDoubleSpinBox()
        self.lower_bound_spin.setDecimals(6)
        self.lower_bound_spin.setRange(1e-10, 1.0)
        self.lower_bound_spin.setSingleStep(1e-5)
        self.lower_bound_spin.setValue(1e-5)
        form.addRow("Lower Bound (ln P):", self.lower_bound_spin)

        # Upper bound
        self.upper_bound_spin = QDoubleSpinBox()
        self.upper_bound_spin.setDecimals(1)
        self.upper_bound_spin.setRange(1.0, 100.0)
        self.upper_bound_spin.setSingleStep(1.0)
        self.upper_bound_spin.setValue(20.0)
        form.addRow("Upper Bound (ln P):", self.upper_bound_spin)

        # Info label
        info_label = QLabel(
            "These bounds apply to optimization and random search.\n"
            "Default: Lower = 1e-5, Upper = 20.0"
        )
        info_label.setStyleSheet("font-style: italic; color: gray; font-size: 9pt;")
        form.addRow("", info_label)

        return group

    def _create_defaults_group(self):
        """Creates the 'Default Parameters' group box."""
        group = QGroupBox("Default Parameters")
        form = QFormLayout(group)

        # Default optimizer
        self.optimizer_combo = QComboBox()
        self.optimizer_combo.addItems(["trust-constr", "L-BFGS-B", "Powell"])
        self.optimizer_combo.setCurrentText("L-BFGS-B")
        form.addRow("Default Scipy Optimizer:", self.optimizer_combo)

        # kint reference model
        self.kint_reference_combo = QComboBox()
        self.kint_reference_combo.addItems(["PDLA (Nguyen 2018, recommended)", "3Ala (Bai 1993)"])
        self.kint_reference_combo.setToolTip(
            "Reference model for intrinsic exchange rate (kint) calculation.\n"
            "PDLA: Nguyen et al. 2018 corrected reference rates (recommended).\n"
            "3Ala: Older Bai et al. 1993 alanine-tripeptide rates."
        )
        form.addRow("kint Reference Model:", self.kint_reference_combo)

        # Info label
        info_label = QLabel(
            "The default optimizer and kint reference will be used in the ExPfact Fitting tab."
        )
        info_label.setStyleSheet("font-style: italic; color: gray; font-size: 9pt;")
        form.addRow("", info_label)

        return group

    def _browse_results_dir(self):
        """Open a directory dialog to select results directory."""
        current_path = self.results_dir_edit.text() or settings.results_dir
        folder = QFileDialog.getExistingDirectory(
            self,
            "Select Results Directory",
            current_path,
            QFileDialog.Option.ShowDirsOnly
        )
        if folder:
            self.results_dir_edit.setText(folder)
            self._save_settings()

    def _browse_logs_dir(self):
        """Open a directory dialog to select logs directory."""
        current_path = self.logs_dir_edit.text() or settings.logs_dir
        folder = QFileDialog.getExistingDirectory(
            self,
            "Select Logs Directory",
            current_path,
            QFileDialog.Option.ShowDirsOnly
        )
        if folder:
            self.logs_dir_edit.setText(folder)
            self._save_settings()

    def _connect_auto_save(self):
        """Connect all widget change signals to auto-save."""
        self.results_dir_edit.editingFinished.connect(self._save_settings)
        self.logs_dir_edit.editingFinished.connect(self._save_settings)
        self.lower_bound_spin.valueChanged.connect(self._save_settings)
        self.upper_bound_spin.valueChanged.connect(self._save_settings)
        self.optimizer_combo.currentIndexChanged.connect(self._save_settings)
        self.kint_reference_combo.currentIndexChanged.connect(self._save_settings)

    def _load_current_settings(self):
        """Load current settings into the UI controls."""
        self._loading = True
        self.results_dir_edit.setText(settings.get("results_dir", "results"))
        self.logs_dir_edit.setText(settings.get("logs_dir", "logs"))
        self.lower_bound_spin.setValue(settings.pfact_lower_bound)
        self.upper_bound_spin.setValue(settings.pfact_upper_bound)
        self.optimizer_combo.setCurrentText(settings.default_optimizer)
        kint_ref = settings.kint_reference
        self.kint_reference_combo.setCurrentIndex(0 if kint_ref == "PDLA" else 1)
        self._loading = False

    def _save_settings(self):
        """Save settings from UI controls to the settings file."""
        if self._loading:
            return

        lower = self.lower_bound_spin.value()
        upper = self.upper_bound_spin.value()
        if lower >= upper:
            return

        kint_ref = "PDLA" if self.kint_reference_combo.currentIndex() == 0 else "3Ala"
        settings.update({
            "results_dir": self.results_dir_edit.text() or "results",
            "logs_dir": self.logs_dir_edit.text() or "logs",
            "pfact_lower_bound": lower,
            "pfact_upper_bound": upper,
            "default_optimizer": self.optimizer_combo.currentText(),
            "kint_reference": kint_ref,
        })

        os.makedirs(settings.results_dir, exist_ok=True)
        os.makedirs(settings.logs_dir, exist_ok=True)

        self.settingsChanged.emit()

        self._status_label.setText("Settings saved automatically.")
        self._status_timer.start(3000)

    def _reset_to_defaults(self):
        """Reset all settings to their default values."""
        reply = QMessageBox.question(
            self,
            "Reset Settings",
            "Are you sure you want to reset all settings to their default values?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No
        )

        if reply == QMessageBox.StandardButton.Yes:
            settings.reset_to_defaults()
            self._load_current_settings()
            self.settingsChanged.emit()
            QMessageBox.information(
                self,
                "Settings Reset",
                "All settings have been reset to their default values."
            )
