"""
DIVE - application entry point.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    FastAPI application serving the DIVE API and, when it has been
    built, the single-page frontend. DIVE is a local analysis tool: it
    reads result folders directly from the filesystem, so it binds to
    localhost by default and is not intended to be exposed to a network.

Inputs:  HTTP requests from the DIVE frontend.
Outputs: JSON analysis payloads, CSV and text exports, and the static UI.
"""
from __future__ import annotations

import sys
from pathlib import Path

_BACKEND = Path(__file__).resolve().parent
if str(_BACKEND) not in sys.path:
    sys.path.insert(0, str(_BACKEND))

from fastapi import FastAPI, Request  # noqa: E402
from fastapi.middleware.cors import CORSMiddleware  # noqa: E402
from fastapi.responses import FileResponse, JSONResponse  # noqa: E402
from fastapi.staticfiles import StaticFiles  # noqa: E402

from core import bridge  # noqa: E402
from routers import analysis, datasets, differential, ensemble, exports  # noqa: E402

FRONTEND_DIST = _BACKEND.parent / "frontend" / "dist"

app = FastAPI(
    title="DIVE",
    description=(
        "Interactive analysis of ExPfact results: absolute protection and "
        "uptake for a single result, and differential HDX-MS between states."
    ),
    version="1.0.0",
)

# The UI is served from this same origin in production; during development
# it runs on Vite's port, so those origins are allowed explicitly.
app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://localhost:5173", "http://127.0.0.1:5173",
        "http://localhost:4173", "http://127.0.0.1:4173",
    ],
    allow_methods=["*"],
    allow_headers=["*"],
)

app.include_router(datasets.router)
app.include_router(analysis.router)
app.include_router(ensemble.router)
app.include_router(differential.router)
app.include_router(exports.router)


@app.exception_handler(ValueError)
async def value_error_handler(request: Request, exc: ValueError) -> JSONResponse:
    """Surface analysis-level errors as readable messages, not stack traces."""
    return JSONResponse(status_code=400, content={"detail": str(exc)})


@app.get("/api/health")
def health() -> dict:
    """Liveness probe plus the capabilities of the ExPfact core behind it."""
    return {
        "status": "ok",
        "frontend_built": FRONTEND_DIST.is_dir(),
        **bridge.capabilities(),
    }


if FRONTEND_DIST.is_dir():
    app.mount(
        "/assets",
        StaticFiles(directory=FRONTEND_DIST / "assets"),
        name="assets",
    )

    @app.get("/{full_path:path}")
    def spa(full_path: str) -> FileResponse:
        """Serve the single-page app, letting the client handle routing."""
        candidate = FRONTEND_DIST / full_path
        if full_path and candidate.is_file():
            return FileResponse(candidate)
        return FileResponse(FRONTEND_DIST / "index.html")
