#!/usr/bin/env bash
#
# DIVE launcher.
#
# Part of the exPfact suite. Developed by PACI Lab.
# Licensed under the GNU General Public License v2.0 (GPL-2.0).
#
# Builds the frontend if it has not been built, then serves the app on
# localhost. DIVE reads result folders straight off this machine's
# filesystem, so it deliberately binds to the loopback interface only.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HOST="${DIVE_HOST:-127.0.0.1}"
PORT="${DIVE_PORT:-8000}"
PYTHON="${DIVE_PYTHON:-python}"

if ! "$PYTHON" -c "import fastapi, uvicorn" >/dev/null 2>&1; then
  cat >&2 <<'MSG'
DIVE needs fastapi and uvicorn, which were not found on this interpreter.

Activate the project environment first:

    conda activate exPfact-v2
    pip install -r DIVE/requirements.txt

or point DIVE_PYTHON at an interpreter that has them.
MSG
  exit 1
fi

if [ ! -d "$HERE/frontend/dist" ]; then
  echo "Building the DIVE frontend (first run only)…"
  if ! command -v npm >/dev/null 2>&1; then
    echo "npm was not found; install Node.js 18+ to build the interface." >&2
    exit 1
  fi
  (cd "$HERE/frontend" && npm install --no-audit --no-fund && npm run build)
fi

echo
echo "  DIVE is running at http://${HOST}:${PORT}"
echo "  Press Ctrl+C to stop."
echo
exec "$PYTHON" -m uvicorn main:app --app-dir "$HERE/backend" --host "$HOST" --port "$PORT"
