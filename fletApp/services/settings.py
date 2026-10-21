"""
Application settings for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Reads and writes config/settings.json under the project root, with the
    same keys and defaults as the PyQt GUI, so both front-ends share one
    settings file. GUI-only preferences of this app (theme mode, rail state)
    are stored under the "flet_ui" key, which the PyQt GUI ignores.
"""

import json
import os
from typing import Any, Dict

from services.paths import PROJECT_ROOT

DEFAULT_SETTINGS: Dict[str, Any] = {
    "results_dir": "results",
    "logs_dir": "logs",
    "pfact_lower_bound": 1e-5,
    "pfact_upper_bound": 20.0,
    "default_optimizer": "L-BFGS-B",
    "kint_reference": "3Ala",
}

OPTIMIZERS = ["trust-constr", "L-BFGS-B", "Powell"]
KINT_REFERENCES = {"PDLA": "PDLA (Nguyen 2018)", "3Ala": "3Ala (Bai 1993)"}


class Settings:
    """Small JSON-backed settings store; every change is written immediately."""

    def __init__(self, project_root: str = PROJECT_ROOT):
        self.project_root = project_root
        self.config_dir = os.path.join(project_root, "config")
        self.config_file = os.path.join(self.config_dir, "settings.json")
        self._data: Dict[str, Any] = {}
        self.load()

    def load(self) -> None:
        os.makedirs(self.config_dir, exist_ok=True)
        data = dict(DEFAULT_SETTINGS)
        if os.path.exists(self.config_file):
            try:
                with open(self.config_file, "r", encoding="utf-8") as f:
                    data.update(json.load(f))
            except (OSError, json.JSONDecodeError):
                pass
        self._data = data

    def save(self) -> None:
        os.makedirs(self.config_dir, exist_ok=True)
        with open(self.config_file, "w", encoding="utf-8") as f:
            json.dump(self._data, f, indent=4)

    def get(self, key: str, default: Any = None) -> Any:
        return self._data.get(key, DEFAULT_SETTINGS.get(key, default))

    def update(self, values: Dict[str, Any]) -> None:
        self._data.update(values)
        self.save()

    def reset_to_defaults(self) -> None:
        ui = self._data.get("flet_ui")
        self._data = dict(DEFAULT_SETTINGS)
        if ui is not None:
            self._data["flet_ui"] = ui
        self.save()

    # -- GUI-only preferences ------------------------------------------------
    def ui_get(self, key: str, default: Any = None) -> Any:
        return self._data.get("flet_ui", {}).get(key, default)

    def ui_set(self, key: str, value: Any) -> None:
        self._data.setdefault("flet_ui", {})[key] = value
        self.save()

    # -- Resolved paths and typed accessors ----------------------------------
    def _resolve(self, key: str) -> str:
        path = self.get(key)
        if os.path.isabs(path):
            return path
        return os.path.join(self.project_root, path)

    @property
    def results_dir(self) -> str:
        return self._resolve("results_dir")

    @property
    def logs_dir(self) -> str:
        return self._resolve("logs_dir")

    @property
    def pfact_lower_bound(self) -> float:
        return float(self.get("pfact_lower_bound"))

    @property
    def pfact_upper_bound(self) -> float:
        return float(self.get("pfact_upper_bound"))

    @property
    def default_optimizer(self) -> str:
        return self.get("default_optimizer")

    @property
    def kint_reference(self) -> str:
        return self.get("kint_reference")
