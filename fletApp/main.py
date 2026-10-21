#!/usr/bin/env python3
"""
ExPfact 2 — Flet GUI entry point.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Modern, landscape desktop front-end for the ExPfact suite built with
    Flet. It is independent of the PyQt GUI in guiApp/ (which it leaves
    untouched) but shares config/settings.json and drives the same
    python/ scripts with the same command-line arguments.

Usage:
    python fletApp/main.py            # desktop window
    python fletApp/main.py --web      # serve in the browser instead
"""

import os
import sys

APP_DIR = os.path.dirname(os.path.abspath(__file__))
if APP_DIR not in sys.path:
    sys.path.insert(0, APP_DIR)

import flet as ft  # noqa: E402

import services.paths  # noqa: E402,F401  (python/ on sys.path)
from ui.app import App  # noqa: E402


def _pages(app):
    from ui.pages.dive import DivePage
    from ui.pages.fit import FitPage
    from ui.pages.isotopes import IsotopesPage
    from ui.pages.md2pfact import MD2PfactPage
    from ui.pages.pfact2dpred import Pfact2DpredPage
    from ui.pages.settings_page import SettingsPage
    from ui.pages.utilities import UtilitiesPage

    fit = FitPage(app)
    utilities = UtilitiesPage(app)
    fit.prefix_listeners.append(utilities.set_results_prefix)
    return [fit, MD2PfactPage(app), Pfact2DpredPage(app), IsotopesPage(app), DivePage(app), utilities,
            SettingsPage(app)]


async def main(page: ft.Page):
    app = App(page)
    app.mount(_pages(app))


if __name__ == "__main__":
    web = "--web" in sys.argv
    ft.run(main, view=ft.AppView.WEB_BROWSER if web else ft.AppView.FLET_APP,
           assets_dir=os.path.join(APP_DIR, "assets"))
