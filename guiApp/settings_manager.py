"""
ExPfact Suite GUI - Settings Manager

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Provides a singleton SettingsManager that handles loading, saving, and
    accessing application settings (e.g. results/logs directories, protection
    factor bounds, default optimizer, kint reference model) from a JSON
    configuration file.

Inputs:
    project_root path passed to initialize(); settings values read/written
    via get()/set()/update() from the various GUI tabs.

Outputs:
    Reads and writes config/settings.json under the project root; exposes
    the current settings to the rest of the GUI application.
"""

import os
import json
from typing import Any, Dict

# Default settings values
DEFAULT_SETTINGS: Dict[str, Any] = {
    "results_dir": "results",
    "logs_dir": "logs",
    "pfact_lower_bound": 1e-5,
    "pfact_upper_bound": 20.0,
    "default_optimizer": "L-BFGS-B",
    "kint_reference": "3Ala"
}


class SettingsManager:
    """
    Singleton class to manage application settings.

    Settings are stored in a JSON file and loaded on startup.
    Changes are saved immediately when settings are modified.
    """

    _instance = None
    _initialized = False

    def __new__(cls):
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __init__(self):
        if self._initialized:
            return

        self._initialized = True
        self._settings: Dict[str, Any] = {}
        self._config_dir = ""
        self._config_file = ""
        self._project_root = ""

    def initialize(self, project_root: str):
        """
        Initialize the settings manager with the project root directory.

        Parameters
        ----------
        project_root : str
            The root directory of the project where config/ will be created.
        """
        self._project_root = project_root
        self._config_dir = os.path.join(project_root, "config")
        self._config_file = os.path.join(self._config_dir, "settings.json")

        # Ensure config directory exists
        os.makedirs(self._config_dir, exist_ok=True)

        # Load settings from file or use defaults
        self._load_settings()

    def _load_settings(self):
        """Load settings from the JSON file, or use defaults if file doesn't exist."""
        if os.path.exists(self._config_file):
            try:
                with open(self._config_file, 'r', encoding='utf-8') as f:
                    loaded = json.load(f)
                # Merge with defaults to ensure all keys exist
                self._settings = {**DEFAULT_SETTINGS, **loaded}
            except (json.JSONDecodeError, IOError) as e:
                print(f"Warning: Could not load settings file: {e}")
                self._settings = DEFAULT_SETTINGS.copy()
        else:
            self._settings = DEFAULT_SETTINGS.copy()
            # Save defaults to create the file
            self._save_settings()

    def _save_settings(self):
        """Save current settings to the JSON file."""
        try:
            with open(self._config_file, 'w', encoding='utf-8') as f:
                json.dump(self._settings, f, indent=4)
        except IOError as e:
            print(f"Warning: Could not save settings file: {e}")

    def get(self, key: str, default: Any = None) -> Any:
        """
        Get a setting value by key.

        Parameters
        ----------
        key : str
            The setting key to retrieve.
        default : Any, optional
            Default value if key doesn't exist.

        Returns
        -------
        Any
            The setting value.
        """
        return self._settings.get(key, default)

    def set(self, key: str, value: Any, save: bool = True):
        """
        Set a setting value.

        Parameters
        ----------
        key : str
            The setting key to set.
        value : Any
            The value to set.
        save : bool, optional
            Whether to immediately save to file (default True).
        """
        self._settings[key] = value
        if save:
            self._save_settings()

    def get_all(self) -> Dict[str, Any]:
        """Get a copy of all settings."""
        return self._settings.copy()

    def update(self, settings_dict: Dict[str, Any], save: bool = True):
        """
        Update multiple settings at once.

        Parameters
        ----------
        settings_dict : Dict[str, Any]
            Dictionary of settings to update.
        save : bool, optional
            Whether to immediately save to file (default True).
        """
        self._settings.update(settings_dict)
        if save:
            self._save_settings()

    def reset_to_defaults(self, save: bool = True):
        """Reset all settings to their default values."""
        self._settings = DEFAULT_SETTINGS.copy()
        if save:
            self._save_settings()

    def get_results_path(self) -> str:
        """
        Get the absolute path to the results directory.

        Returns
        -------
        str
            Absolute path to results directory.
        """
        results_dir = self._settings.get("results_dir", "results")
        if os.path.isabs(results_dir):
            return results_dir
        return os.path.join(self._project_root, results_dir)

    def get_logs_path(self) -> str:
        """
        Get the absolute path to the logs directory.

        Returns
        -------
        str
            Absolute path to logs directory.
        """
        logs_dir = self._settings.get("logs_dir", "logs")
        if os.path.isabs(logs_dir):
            return logs_dir
        return os.path.join(self._project_root, logs_dir)

    @property
    def results_dir(self) -> str:
        """Shortcut property for results directory path."""
        return self.get_results_path()

    @property
    def logs_dir(self) -> str:
        """Shortcut property for logs directory path."""
        return self.get_logs_path()

    @property
    def pfact_lower_bound(self) -> float:
        """Shortcut property for pfact lower bound."""
        return self._settings.get("pfact_lower_bound", DEFAULT_SETTINGS["pfact_lower_bound"])

    @property
    def pfact_upper_bound(self) -> float:
        """Shortcut property for pfact upper bound."""
        return self._settings.get("pfact_upper_bound", DEFAULT_SETTINGS["pfact_upper_bound"])

    @property
    def default_optimizer(self) -> str:
        """Shortcut property for default optimizer."""
        return self._settings.get("default_optimizer", DEFAULT_SETTINGS["default_optimizer"])

    @property
    def kint_reference(self) -> str:
        """Shortcut property for kint reference model ('PDLA' or '3Ala')."""
        return self._settings.get("kint_reference", DEFAULT_SETTINGS["kint_reference"])


# Global singleton instance
settings = SettingsManager()
