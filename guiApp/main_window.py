"""
ExPfact Suite GUI - Main Window

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the main window of the application, ExPfactGUI. It sets up the
    main structure including the tabbed interface, the console/log output
    area, and the status bar. It also contains the core logic for running
    external Python scripts as subprocesses and handling their output. The
    individual tabs are imported from the 'tabs' module and added to the
    main window's tab widget.

Inputs:
    User interactions via the individual tab widgets (file paths, fitting
    parameters, settings); resolves PROJECT_ROOT/script paths at startup.

Outputs:
    Launches scripts in python/ as QProcess subprocesses, streams their
    stdout to the console tab, parses any JSON result they emit, and
    persists application settings via the settings manager.
"""

import sys
import os
import json
from datetime import datetime
from PyQt6.QtWidgets import (
    QMainWindow, QTabWidget, QWidget, QVBoxLayout, QHBoxLayout,
    QTextEdit, QMessageBox, QStatusBar, QFileDialog, QPushButton, QLabel
)
from PyQt6.QtCore import QProcess, pyqtSignal, QProcessEnvironment

# We will move the tab classes into these new files.
from tabs.expfact_tab import ExpfactTab
from tabs.md2pfact_tab import MD2PfactTab
from tabs.pfact2dpred_tab import Pfact2DpredTab
from tabs.isotopes_tab import IsotopesTab
from tabs.utilities_tab import UtilitiesTab
from tabs.analysis_tab import AnalysisTab
from tabs.settings_tab import SettingsTab
from settings_manager import settings

# --- NEW Global Configuration and Path Setup ---
# This logic determines the correct paths whether running as a script or a frozen app.
if getattr(sys, 'frozen', False):
    # If the application is run as a bundle, the PyInstaller bootloader
    # extends the sys module by a flag frozen=True and sets the sys._MEIPASS
    # attribute to the path of the temporary folder.
    PROJECT_ROOT = sys._MEIPASS
    GUI_APP_LOCATION = PROJECT_ROOT
else:
    # Running as a normal .py script
    GUI_APP_LOCATION = os.path.dirname(os.path.abspath(__file__))
    PROJECT_ROOT = os.path.dirname(GUI_APP_LOCATION)

# Initialize settings manager with project root
settings.initialize(PROJECT_ROOT)

# These paths will now be correct in both modes
RESULTS_DIR = settings.results_dir
SCRIPT_DIR = os.path.join(PROJECT_ROOT, 'python')

# Ensure the results directory exists and change the working directory
os.makedirs(RESULTS_DIR, exist_ok=True)
os.chdir(RESULTS_DIR)

def get_script_path(script_name):
    """Constructs the full path to a script in the SCRIPT_DIR."""
    return os.path.join(SCRIPT_DIR, script_name)

# --- Main Application Window ---
class ExPfactGUI(QMainWindow):
    """
    The main window class for the ExPfact Suite GUI.

    This class orchestrates the main user interface, including the tabbed
    layout for different tools. It provides shared functionality for all tabs,
    such as running external processes and displaying log messages.
    """
    processFinishedWithJson = pyqtSignal(dict)

    def __init__(self):
        super().__init__()
        self.setWindowTitle("ExPfact Suite GUI")
        self.setGeometry(100, 100, 850, 800)

        self.process = None
        self.process_output_buffer = ""

        self.central_widget = QWidget()
        self.setCentralWidget(self.central_widget)
        self.main_layout = QVBoxLayout(self.central_widget)

        self.tab_widget = QTabWidget()
        self.main_layout.addWidget(self.tab_widget)

        # Instantiate and add tabs
        self.expfact_tab = ExpfactTab(self)
        self.md2pfact_tab = MD2PfactTab(self)
        self.pfact2dpred_tab = Pfact2DpredTab(self)
        self.isotopes_tab = IsotopesTab(self)
        self.utilities_tab = UtilitiesTab(self)
        self.analysis_tab = AnalysisTab(self)
        self.settings_tab = SettingsTab(self)
        self.console_tab = self._create_console_tab()

        self.tab_widget.addTab(self.expfact_tab, "ExPfact Fitting")
        self.tab_widget.addTab(self.md2pfact_tab, "MD to Pfact")
        self.tab_widget.addTab(self.pfact2dpred_tab, "Pfact to Dpred")
        self.tab_widget.addTab(self.isotopes_tab, "Isotopic Envelopes")
        self.tab_widget.addTab(self.analysis_tab, "Analysis")
        self.tab_widget.addTab(self.utilities_tab, "Utilities")
        self.tab_widget.addTab(self.console_tab, "Console Output")
        self.tab_widget.addTab(self.settings_tab, "Settings")

        # Connect signals between tabs for cross-communication
        self.expfact_tab.prefixChanged.connect(
            self.utilities_tab.update_desc_stats_prefix
        )

        # Connect settings changes to update components dynamically
        self.settings_tab.settingsChanged.connect(self._on_settings_changed)
        self.settings_tab.settingsChanged.connect(self.expfact_tab.on_settings_changed)

        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)
        self.status_bar.showMessage("ExPfact Suite GUI Ready. Developed by Mahmoud Shalash, Paci Lab, The University of Bologna.")

    def _create_console_tab(self):
        """Creates the Console Output tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        # Header with action buttons
        header_layout = QHBoxLayout()
        header_label = QLabel("<b>Console Output</b> - All script output and messages are displayed here.")
        header_label.setStyleSheet("font-style: italic; color: gray;")
        save_session_btn = QPushButton("Save Session")
        save_session_btn.setMaximumWidth(150)
        save_session_btn.clicked.connect(self._save_console_session)
        clear_console_btn = QPushButton("Clear Console")
        clear_console_btn.setMaximumWidth(150)
        clear_console_btn.clicked.connect(self._clear_console)
        header_layout.addWidget(header_label)
        header_layout.addStretch()
        header_layout.addWidget(save_session_btn)
        header_layout.addWidget(clear_console_btn)
        layout.addLayout(header_layout)

        # Console text area
        self.log_output_area = QTextEdit()
        self.log_output_area.setReadOnly(True)
        self.log_output_area.setFontFamily("monospace")
        self.log_output_area.setStyleSheet("QTextEdit { background-color: #1e1e1e; color: #d4d4d4; }")
        layout.addWidget(self.log_output_area)

        return tab

    def _log_message(self, message, is_error=False):
        """Appends a message to the log area."""
        if is_error:
            self.log_output_area.append(f"<font color='red'><b>ERROR:</b> {message.strip()}</font>")
        else:
            self.log_output_area.append(message.strip())
        self.log_output_area.ensureCursorVisible()

    def _clear_console(self):
        """Clears the console output area."""
        self.log_output_area.clear()
        self._log_message("<i>Console cleared.</i>")

    def _save_console_session(self):
        """Save all current console output to a timestamped .txt file."""
        text = self.log_output_area.toPlainText()
        if not text.strip():
            QMessageBox.information(self, "Nothing to Save", "The console is empty.")
            return
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        filename = f"session_{timestamp}.txt"
        save_dir = settings.logs_dir
        os.makedirs(save_dir, exist_ok=True)
        save_path = os.path.join(save_dir, filename)
        try:
            with open(save_path, "w", encoding="utf-8") as f:
                f.write(text)
            self._log_message(f"<i>Session saved to: {save_path}</i>")
        except OSError as e:
            QMessageBox.warning(self, "Save Failed", f"Could not save session:\n{e}")

    def _on_settings_changed(self):
        """Handle settings changes - update working directory."""
        global RESULTS_DIR
        RESULTS_DIR = settings.results_dir
        os.makedirs(RESULTS_DIR, exist_ok=True)
        os.chdir(RESULTS_DIR)
        self._log_message(f"<i>Settings updated. Working directory: {RESULTS_DIR}</i>")

    def _browse_file(self, line_edit, caption="Open File", file_filter="All Files (*.*)"):
        """Opens a file dialog and sets the selected file path to a line edit."""
        file_name, _ = QFileDialog.getOpenFileName(self, caption, "", file_filter)
        if file_name:
            line_edit.setText(file_name)

    def _browse_save_file(self, line_edit, caption="Save File", file_filter="All Files (*.*)"):
        """Opens a save-file dialog and sets the selected path to a line edit."""
        file_name, _ = QFileDialog.getSaveFileName(self, caption, "", file_filter)
        if file_name:
            line_edit.setText(file_name)

    def _browse_multiple_files(self, list_widget, caption="Open Files", file_filter="All Files (*.*)"):
        """Opens a file dialog for multiple files and adds them to a list widget."""
        file_names, _ = QFileDialog.getOpenFileNames(self, caption, "", file_filter)
        if file_names:
            for name in file_names:
                list_widget.addItem(name)

    def _run_script(self, script_name, args_list):
        """
        Executes a given script as an external process in a clean environment.
        """
        if self.process and self.process.state() == QProcess.ProcessState.Running:
            QMessageBox.warning(self, "Process Busy", "Another process is already running.")
            return
        full_script_path = get_script_path(script_name)
        if not os.path.exists(full_script_path):
            self._log_message(f"Script not found: {full_script_path}", is_error=True)
            self.status_bar.showMessage(f"Error: Script not found: {script_name}")
            return

        self.process_output_buffer = ""
        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.process.readyReadStandardOutput.connect(self._handle_stdout)
        self.process.finished.connect(self._process_finished)

        # Create a clean environment to shield the subprocess from potentially
        # conflicting variables like PYTHONPATH from the parent terminal.
        env = QProcessEnvironment.systemEnvironment()
        env.remove("PYTHONPATH")
        env.remove("PYTHONHOME")
        self.process.setProcessEnvironment(env)

        executable_path = sys.executable
        command_display = f"{os.path.basename(executable_path)} {os.path.basename(full_script_path)} {' '.join(args_list)}"
        self._log_message(f"<b>--- Running Command ---</b>\n{command_display}\n<b>--- Live Output ---</b>")
        self.status_bar.showMessage(f"Running {script_name}...")
        self._toggle_run_buttons(enable=False)
        self.process.start(executable_path, [full_script_path] + args_list)

    def _toggle_run_buttons(self, enable=True):
        """Enables or disables all 'run' buttons across the application."""
        buttons = self.findChildren(QPushButton)
        for button in buttons:
            if "run_" in button.objectName().lower():
                button.setEnabled(enable)

    def _handle_stdout(self):
        """Reads and logs output from the running process."""
        data = self.process.readAllStandardOutput().data().decode(errors='ignore')
        self.process_output_buffer += data
        if data.strip() and "{" not in data and "}" not in data:
            self._log_message(data)

    def _process_finished(self, exit_code, exit_status):
        """Handles the completion of the external process."""
        self._toggle_run_buttons(enable=True)
        final_message = "Process completed."
        is_error = False
        if exit_status == QProcess.ExitStatus.CrashExit:
            final_message = "Process crashed."
            is_error = True
        elif exit_code != 0:
            final_message = f"Process failed (code: {exit_code})."
            is_error = True

        self._log_message(f"<b>--- {'Error' if is_error else 'Process finished successfully'} ---</b>", is_error=is_error)
        self.status_bar.showMessage(final_message)

        json_output = None
        if not is_error and self.process_output_buffer:
            try:
                start_brace = self.process_output_buffer.find('{')
                end_brace = self.process_output_buffer.rfind('}')
                if start_brace != -1 and end_brace != -1:
                    json_str = self.process_output_buffer[start_brace:end_brace+1]
                    json_output = json.loads(json_str)
                if isinstance(json_output, dict) and "error" in json_output:
                    self._log_message(json_output["error"], is_error=True)
                    self.process = None
                    return
            except (json.JSONDecodeError, TypeError):
                pass

        if json_output: 
            self.processFinishedWithJson.emit(json_output)

        self.process = None