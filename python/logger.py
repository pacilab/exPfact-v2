"""
Logging Setup for the exPfact Package

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Sets up a shared logger instance ("expfact") that writes log
    messages to a dated log file in the 'logs' directory, creating the
    directory if needed. Importing modules simply `from logger import log`.

Inputs:
    None (reads only the current date to name the log file).

Outputs:
    logs/<YYYYMMDD>.log - appended log file with timestamped messages.
"""

import logging
import os
from datetime import date
from pathlib import Path

# --- Constants ---
LOG_DIR = Path("logs")
LOG_FILE = LOG_DIR / f"{date.today().strftime('%Y%m%d')}.log"

# --- Ensure log directory exists ---
LOG_DIR.mkdir(exist_ok=True)

# --- Configure logger ---
log = logging.getLogger("expfact")
log.setLevel(logging.DEBUG)

# Avoid adding multiple handlers if the logger is imported multiple times
if not log.hasHandlers():
    file_handler = logging.FileHandler(LOG_FILE, mode='a', encoding='utf-8')
    formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
    file_handler.setFormatter(formatter)
    log.addHandler(file_handler)