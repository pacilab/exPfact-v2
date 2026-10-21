"""
Tests for services.settings: a corrupt settings file is protected, and GUI
preferences changed meanwhile are kept and merged back.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Run with:  python -m pytest fletApp/tests -q
"""
from __future__ import annotations

import json
import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from services.settings import Settings  # noqa: E402


def test_corrupt_file_is_kept_and_ui_preferences_survive():
    with tempfile.TemporaryDirectory() as tmp:
        cfg = os.path.join(tmp, "config", "settings.json")
        os.makedirs(os.path.dirname(cfg))
        with open(cfg, "w") as f:
            f.write("{not json")
        s = Settings(project_root=tmp)
        assert s.load_error and os.path.isfile(cfg + ".bak")
        s.ui_set("theme", "dark")
        assert open(cfg).read() == "{not json"            # the bad file is untouched
        assert Settings(project_root=tmp).ui_get("theme") == "dark"
        s.update({"kint_reference": "PDLA"})               # a deliberate save replaces it
        data = json.load(open(cfg))
        assert data["kint_reference"] == "PDLA" and data["flet_ui"]["theme"] == "dark"
        assert not os.path.exists(s.ui_pending_file)
        assert not [n for n in os.listdir(os.path.dirname(cfg)) if n.endswith(".tmp")]
