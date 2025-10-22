#!/usr/bin/env python3

"""
ExPfact Suite GUI - Main Application Launcher

This script serves as the entry point for the ExPfact Suite GUI application.
It initializes the QApplication, loads the main window, applies a theme,
and starts the event loop.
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