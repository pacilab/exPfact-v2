"""
ExPfact Suite GUI - Settings Tab

This module defines the user interface for the 'Settings' tab.
It allows users to configure global application settings such as
output directories, optimization bounds, and default parameters.
"""

import os
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLineEdit,
    QPushButton, QDoubleSpinBox, QComboBox, QGroupBox, QMessageBox,
    QFileDialog, QLabel
)
from PyQt6.QtCore import pyqtSignal

from settings_manager import settings, DEFAULT_SETTINGS


class SettingsTab(QWidget):
    """
    A QWidget that provides the user interface for configuring application settings.
    """
    settingsChanged = pyqtSignal()

    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self._setup_ui()
        self._load_current_settings()

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        main_layout = QVBoxLayout(self)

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

        self.save_button = QPushButton("Save Settings")
        self.save_button.setMinimumWidth(150)
        self.save_button.clicked.connect(self._save_settings)

        self.reset_button = QPushButton("Reset to Defaults")
        self.reset_button.setMinimumWidth(150)
        self.reset_button.clicked.connect(self._reset_to_defaults)

        buttons_layout.addWidget(self.reset_button)
        buttons_layout.addWidget(self.save_button)
        buttons_layout.addStretch()

        main_layout.addLayout(buttons_layout)
        main_layout.addStretch()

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
        group = QGroupBox("Protection Factor Bounds")
        form = QFormLayout(group)

        # Lower bound
        self.lower_bound_spin = QDoubleSpinBox()
        self.lower_bound_spin.setDecimals(6)
        self.lower_bound_spin.setRange(1e-10, 1.0)
        self.lower_bound_spin.setSingleStep(1e-5)
        self.lower_bound_spin.setValue(1e-5)
        form.addRow("Lower Bound:", self.lower_bound_spin)

        # Upper bound
        self.upper_bound_spin = QDoubleSpinBox()
        self.upper_bound_spin.setDecimals(1)
        self.upper_bound_spin.setRange(1.0, 100.0)
        self.upper_bound_spin.setSingleStep(1.0)
        self.upper_bound_spin.setValue(16.0)
        form.addRow("Upper Bound:", self.upper_bound_spin)

        # Info label
        info_label = QLabel(
            "These bounds apply to optimization and random search.\n"
            "Default: Lower = 1e-5, Upper = 16.0"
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
        self.optimizer_combo.setCurrentText("trust-constr")
        form.addRow("Default Scipy Optimizer:", self.optimizer_combo)

        # Info label
        info_label = QLabel(
            "The default optimizer will be pre-selected in the ExPfact Fitting tab."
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

    def _load_current_settings(self):
        """Load current settings into the UI controls."""
        self.results_dir_edit.setText(settings.get("results_dir", "results"))
        self.logs_dir_edit.setText(settings.get("logs_dir", "logs"))
        self.lower_bound_spin.setValue(settings.pfact_lower_bound)
        self.upper_bound_spin.setValue(settings.pfact_upper_bound)
        self.optimizer_combo.setCurrentText(settings.default_optimizer)

    def _save_settings(self):
        """Save settings from UI controls to the settings file."""
        # Validate bounds
        lower = self.lower_bound_spin.value()
        upper = self.upper_bound_spin.value()

        if lower >= upper:
            QMessageBox.warning(
                self,
                "Invalid Bounds",
                "Lower bound must be less than upper bound."
            )
            return

        # Update settings
        settings.update({
            "results_dir": self.results_dir_edit.text() or "results",
            "logs_dir": self.logs_dir_edit.text() or "logs",
            "pfact_lower_bound": lower,
            "pfact_upper_bound": upper,
            "default_optimizer": self.optimizer_combo.currentText()
        })

        # Ensure directories exist
        results_path = settings.results_dir
        logs_path = settings.logs_dir
        os.makedirs(results_path, exist_ok=True)
        os.makedirs(logs_path, exist_ok=True)

        # Emit signal to notify other components
        self.settingsChanged.emit()

        QMessageBox.information(
            self,
            "Settings Saved",
            f"Settings have been saved successfully.\n\n"
            f"Results directory: {results_path}\n"
            f"Logs directory: {logs_path}"
        )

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
