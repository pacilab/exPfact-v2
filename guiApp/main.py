#!/usr/bin/env python3

"""
ExPfact Suite GUI - Main Application Launcher

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Entry point for the ExPfact Suite GUI application. Initializes the
    QApplication, loads the main window, applies the (optional) dark theme,
    and starts the Qt event loop.

Inputs:
    None (no command-line arguments); reads the optional qdarktheme
    package if installed.

Outputs:
    Launches the ExPfactGUI main window and runs the application until
    the user closes it.
"""

import sys
from PyQt6.QtWidgets import QApplication

from main_window import ExPfactGUI

def main():
    """Initializes and runs the PyQt application."""
    app = QApplication(sys.argv)

    try:
        import qdarktheme
        app.setStyleSheet(qdarktheme.load_stylesheet())
    except ImportError:
        print("qdarktheme not found. Using default system theme.")
        pass

    main_win = ExPfactGUI()
    main_win.show()

    # Start the application's event loop.
    sys.exit(app.exec())

if __name__ == '__main__':
    main()