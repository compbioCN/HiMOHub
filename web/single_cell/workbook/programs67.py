"""Serve only the four portal views of the pooled program landscape."""

from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILES = {
    "/api/landscape": ("landscape.json", "application/json", ""),
    "/maps/landscape.xlsx": (
        "Program_landscape.xlsx",
        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        "Program_landscape.xlsx",
    ),
    "/maps/Program_landscape.html": (
        "Program_landscape.html",
        "application/octet-stream",
        "Program_landscape.html",
    ),
    "/workspace.js": ("workspace.js", "text/javascript", ""),
}


def handle(handler, path):
    if path not in FILES:
        return False
    name, mime, download = FILES[path]
    handler.send(200, (ROOT / name).read_bytes(), mime, download)
    return True
