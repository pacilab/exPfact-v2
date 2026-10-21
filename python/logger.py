"""
Logging Setup for the exPfact Package

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Sets up a shared logger instance ("expfact") that writes log
    messages to a dated log file, creating the directory if needed.
    Importing modules simply `from logger import log`.

    Every line carries a run id and the process id, so the lines of
    concurrent runs, and of the worker processes of one run, can be told
    apart in the shared daily file. The GUI sets both through the
    environment: EXPFACT_LOG_DIR (its Settings logs folder) and
    EXPFACT_RUN_ID (the script and its start time). Run from a shell,
    the log goes to ./logs and the run id is the script name and start time.

Inputs:
    EXPFACT_LOG_DIR, EXPFACT_RUN_ID environment variables (optional).

Outputs:
    <log dir>/<YYYYMMDD>.log - appended log file with timestamped messages.
"""

import logging
import os
import sys
import time
from datetime import date
from pathlib import Path

# --- Constants ---
LOG_DIR = Path(os.environ.get("EXPFACT_LOG_DIR") or "logs")
LOG_FILE = LOG_DIR / f"{date.today().strftime('%Y%m%d')}.log"
RUN_ID = os.environ.get("EXPFACT_RUN_ID") or (
    f"{Path(sys.argv[0]).stem or 'python'}-{time.strftime('%Y%m%dT%H%M%S')}")
# Child processes (multiprocessing workers, annealing stages) inherit the id.
os.environ.setdefault("EXPFACT_RUN_ID", RUN_ID)

# --- Configure logger ---
log = logging.getLogger("expfact")
log.setLevel(logging.DEBUG)

# Avoid adding multiple handlers if the logger is imported multiple times
if not log.hasHandlers():
    try:
        LOG_DIR.mkdir(parents=True, exist_ok=True)
        handler = logging.FileHandler(LOG_FILE, mode='a', encoding='utf-8')
    except OSError:
        handler = logging.StreamHandler(sys.stderr)   # unwritable log folder: never fail the run
    formatter = logging.Formatter(
        f'%(asctime)s - [{RUN_ID} pid %(process)d] - %(levelname)s - %(message)s')
    handler.setFormatter(formatter)
    log.addHandler(handler)
