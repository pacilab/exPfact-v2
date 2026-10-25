"""
Project paths for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Resolves the project root and the python/ script directory, and puts
    python/ on sys.path so the core readers (read.py, kint.py, ...) can be
    imported in-process. python/ is used read-only.
"""

import os
import sys

FLET_APP_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROJECT_ROOT = os.path.dirname(FLET_APP_DIR)
SCRIPT_DIR = os.path.join(PROJECT_ROOT, "python")

if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)


def script_path(script_name: str) -> str:
    """Full path to a script in python/."""
    return os.path.join(SCRIPT_DIR, script_name)
