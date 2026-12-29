"""Run the HiMOHub matrix workspace offline using a synthetic protein example."""

import argparse
import csv
import io
import json
import re
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parent
DEMO = ROOT / "demo"
POLICY = (
    "default-src 'none'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; "
    "script-src 'self'; worker-src 'self'; connect-src 'none'; frame-ancestors 'none'; "
    "base-uri 'none'; form-action 'none'"
)
TYPES = {
    ".css": "text/css",
    ".js": "text/javascript",
    ".svg": "image/svg+xml",
    ".tsv": "text/tab-separated-values",
    ".zip": "application/zip",
}


def example():
    matrix = (DEMO / "protein.tsv").read_text(encoding="utf-8")
    groups = (DEMO / "protein-groups.tsv").read_text(encoding="utf-8")
    rows = list(csv.reader(matrix.splitlines(), delimiter="\t"))
    description = {
        "title": "Synthetic protein abundances",
        "synthetic": True,
        "accession": "Example TSV",
        "samples": len(rows[0]) - 1,
        "features": len(rows) - 1,
        "preview": [row[:5] for row in rows[:4]],
        "groups": list(csv.reader(groups.splitlines(), delimiter="\t"))[:5],
        "hint": "Use one protein per row and one sample per column. Supply log₂ abundances.",
        "detail": "Synthetic log₂ abundances in two independent groups of four samples.",
    }
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, "w") as bundle:
        bundle.writestr("protein.tsv", matrix)
        bundle.writestr("protein-groups.tsv", groups)
        bundle.writestr("README.txt", description["detail"])
    return {
        "/v30/samples50.js": b"window.samples50="
        + json.dumps({"protein": description}).encode(),
        "/v30/demo50-protein.js": b"self.demo47="
        + json.dumps({"matrix": matrix, "meta": groups}).encode(),
        "/workspace/examples/protein.tsv": matrix.encode(),
        "/workspace/examples/protein-groups.tsv": groups.encode(),
        "/workspace/examples/protein.zip": archive.getvalue(),
    }


def resources():
    with (ROOT / "frontend.tsv").open(encoding="utf-8", newline="") as manifest:
        paths = {
            row["route"]: ROOT / row["path"]
            for row in csv.DictReader(manifest, delimiter="\t")
        }
    template = paths["/workspace"].read_bytes()
    # These controls are normally inserted by the production navigation frame.
    template = template.replace(
        b"</head>",
        b'<link rel="stylesheet" href="/v30/significance63.css">'
        b'<script src="/v30/plot-frame61.js"></script>'
        b'<script src="/v30/significance63.js"></script>'
        b'<script src="/v30/saved63.js"></script></head>',
    )
    files = example()
    needed = set(
        re.findall(r'(?:src|href)="(/[^"]+\.(?:js|css|svg))"', template.decode())
    )
    needed.update({"/v30/workcalc47.js", "/v30/metrics50.js"})
    for route in needed - files.keys():
        files[route] = paths[route].read_bytes()
    files["/v30/preview50-protein.svg"] = files["/v30/brand.svg"]
    files["/preview.css"] = (DEMO / "preview.css").read_bytes()
    files["/"] = files["/workspace"] = template.replace(
        b"</head>", b'<link rel="stylesheet" href="/preview.css"></head>'
    )
    return files


class Preview(BaseHTTPRequestHandler):
    """Read only the public files explicitly assembled at startup."""

    def do_GET(self):
        path = urlsplit(self.path).path
        body = self.server.files.get(path)
        if body is None:
            self.send_error(404)
            return
        mime = TYPES.get(Path(path).suffix, "text/html")
        self.send_response(200)
        self.send_header(
            "Content-Type",
            mime + ("" if mime == "application/zip" else "; charset=utf-8"),
        )
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Content-Security-Policy", POLICY)
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)


def server(port):
    files = resources()
    httpd = ThreadingHTTPServer(("127.0.0.1", port), Preview)
    httpd.files = files
    return httpd


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8080)
    with server(parser.parse_args().port) as httpd:
        print(f"Open http://127.0.0.1:{httpd.server_port}/workspace", flush=True)
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            pass
