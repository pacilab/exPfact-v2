"""
Application settings for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Reads and writes config/settings.json under the project root. GUI-only
    preferences of this app (theme mode, rail state, palette) are stored
    under the "flet_ui" key.

    Writes are atomic (a temporary file of its own + rename), so a crash
    mid-write never leaves a truncated file and two windows never publish
    each other's half-written file. A file that cannot be parsed is copied
    to settings.json.bak and is not overwritten until the user saves a
    change (load_error says why); meanwhile GUI preferences are kept in
    settings.ui-pending.json and merged back in. Values of the wrong type
    fall back to defaults.
"""

import json
import os
import shutil
import tempfile
from typing import Any, Dict, List, Optional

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


def _valid(key: str, value: Any) -> bool:
    """Whether *value* is usable for setting *key*."""
    if key in ("results_dir", "logs_dir"):
        return isinstance(value, str) and bool(value.strip())
    if key in ("pfact_lower_bound", "pfact_upper_bound"):
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if key == "default_optimizer":
        return value in OPTIMIZERS
    if key == "kint_reference":
        return value in KINT_REFERENCES
    if key == "flet_ui":
        return isinstance(value, dict)
    return True


class Settings:
    """Small JSON-backed settings store; every change is written immediately."""

    def __init__(self, project_root: str = PROJECT_ROOT):
        self.project_root = project_root
        self.config_dir = os.path.join(project_root, "config")
        self.config_file = os.path.join(self.config_dir, "settings.json")
        # GUI preferences changed while a bad settings file is protected
        self.ui_pending_file = os.path.join(self.config_dir, "settings.ui-pending.json")
        self._data: Dict[str, Any] = {}
        self.load_error: Optional[str] = None   # why the file on disk was not used
        self.ignored: List[str] = []            # keys whose stored value had the wrong type
        self._protect_file = False              # True while a bad file must not be overwritten
        self.load()

    def load(self) -> None:
        os.makedirs(self.config_dir, exist_ok=True)
        data = dict(DEFAULT_SETTINGS)
        self.load_error, self.ignored, self._protect_file = None, [], False
        if os.path.exists(self.config_file):
            try:
                with open(self.config_file, "r", encoding="utf-8") as f:
                    stored = json.load(f)
                if not isinstance(stored, dict):
                    raise ValueError("the file does not hold a JSON object")
                for key, value in stored.items():
                    if _valid(key, value):
                        data[key] = value
                    else:
                        self.ignored.append(key)
            except (OSError, ValueError) as exc:   # JSONDecodeError is a ValueError
                backup = self.config_file + ".bak"
                try:
                    shutil.copy2(self.config_file, backup)
                except OSError:
                    backup = None
                self.load_error = (f"{self.config_file} could not be read ({exc}); defaults are in use"
                                   + (f" and the file was copied to {backup}" if backup else "") + ".")
                self._protect_file = True
        self._data = data
        pending = self._read_ui_pending()
        if pending:
            self._data.setdefault("flet_ui", {}).update(pending)
            if not self._protect_file:
                self.save()   # merged into a good file: the side file is no longer needed

    def _read_ui_pending(self) -> Dict[str, Any]:
        try:
            with open(self.ui_pending_file, "r", encoding="utf-8") as f:
                pending = json.load(f)
            return pending if isinstance(pending, dict) else {}
        except (OSError, ValueError):
            return {}

    def _write_atomic(self, path: str, data: Any) -> None:
        fd, tmp = tempfile.mkstemp(dir=os.path.dirname(path), prefix=os.path.basename(path) + ".",
                                   suffix=".tmp")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=4)
            os.replace(tmp, path)
        except BaseException:
            try:
                os.remove(tmp)
            except OSError:
                pass
            raise

    def save(self, force: bool = False) -> None:
        """Atomic write. A file that failed to load is kept until a deliberate (*force*) save."""
        if self._protect_file and not force:
            return
        os.makedirs(self.config_dir, exist_ok=True)
        self._write_atomic(self.config_file, self._data)
        self._protect_file = False
        if os.path.exists(self.ui_pending_file):
            try:
                os.remove(self.ui_pending_file)   # its preferences are in _data, now on disk
            except OSError:
                pass

    def get(self, key: str, default: Any = None) -> Any:
        return self._data.get(key, DEFAULT_SETTINGS.get(key, default))

    def update(self, values: Dict[str, Any]) -> None:
        """A deliberate change from the Settings page: written even over a bad file (backed up)."""
        self._data.update({k: v for k, v in values.items() if _valid(k, v)})
        self.save(force=True)

    def reset_to_defaults(self) -> None:
        ui = self._data.get("flet_ui")
        self._data = dict(DEFAULT_SETTINGS)
        if ui is not None:
            self._data["flet_ui"] = ui
        self.save(force=True)

    # -- GUI-only preferences ------------------------------------------------
    def ui_get(self, key: str, default: Any = None) -> Any:
        return self._data.get("flet_ui", {}).get(key, default)

    def ui_set(self, key: str, value: Any) -> None:
        self._data.setdefault("flet_ui", {})[key] = value
        if self._protect_file:
            # the bad settings file stays untouched; keep the preference beside it
            os.makedirs(self.config_dir, exist_ok=True)
            self._write_atomic(self.ui_pending_file, self._data["flet_ui"])
        else:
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
