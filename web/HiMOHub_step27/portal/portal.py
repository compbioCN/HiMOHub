"""Local HiMOHub portal. The service binds only to the loopback interface."""

from engine import *
import recurrence, indexed, sys

sys.path.insert(0, str(P.parent))
from perstudy import service as sc14
from omics import service as mol14
import discovery14, version15, version16, version17
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlsplit
import io, argparse, threading, shutil
import numpy as np
from PIL import Image
from scipy.sparse import load_npz
import atlas52


@lru_cache(2)
def matrices(local):
    return load_npz(R / ("X_umap" + ("_within" if local else "") + ".npz"))


@lru_cache(32)
def render(lineage="", cluster="", mode="", local=""):
    if local and not lineage:
        raise ValueError("Select a lineage for a within-lineage map")
    if mode not in atlas52.MODES:
        raise ValueError("Unknown modality")
    K = matrices(bool(local))
    z = records("atlas")
    allowed = {r["lineage"] for r in z}
    if lineage and lineage not in allowed:
        raise ValueError("Unknown lineage")
    rows = [
        r
        for r in z
        if (not lineage or r["lineage"] == lineage) and (not cluster or cluster == r["cluster"])
    ]
    return atlas52.draw(rows, K, mode, bool(lineage), annotate=False)[:2]


@lru_cache(24)
def atlas_view(ids, mode, local, by_cluster):
    selected = set(ids)
    rows = [r for r in records("atlas") if int(r["id"]) in selected]
    return atlas52.response(rows, matrices(local), mode, by_cluster)


def execute(q, mod=""):
    h = Explorer()
    try:
        a = h.ask(q, mod)
        a["atlas_version"] = version
        return a
    finally:
        h.close()


def output_tsv(rows):
    f = io.StringIO()
    if rows:
        keys = list(dict.fromkeys(k for row in rows for k in row))
        out = csv.DictWriter(f, fieldnames=keys, delimiter="\t")
        out.writeheader()
        out.writerows(rows)
    return f.getvalue()


def handle(path, args):
    if path == "/api/contrast18":
        import contrast18

        return contrast18.serve(args)
    name = args.get("id", "")
    q = args.get("q", "")

    def obj(data):
        return "application/json", json.dumps(data, ensure_ascii=False, allow_nan=False), ""

    if path == "/api/results17":
        return obj(version17.run(args))
    if path == "/api/results16":
        return obj(version16.run(args))
    if path == "/api/analysis15":
        return obj(version15.run(args))
    if path == "/api/state15":
        return obj(version15.cs.query(args))
    if path == "/api/donor15":
        return obj(version15.de.query(args))
    if path == "/api/donor15.tsv":
        key, body = version15.de.download(args)
        return (
            ("application/gzip" if key.endswith(".gz") else "text/tab-separated-values"),
            body,
            key,
        )
    if path == "/api/study14":
        return obj(sc14.query(args))
    if path == "/api/omics14":
        return obj(mol14.query(args))
    if path == "/api/omdownload":
        key = args["key"]
        f = mol14.file(key)
        return "application/octet-stream", f.read_bytes(), "HiMOHub_" + key + ".npz"
    if path == "/api/landscape":
        return "application/json", (P.parent / "landscape/data.json").read_bytes(), ""
    if path in ["/api/registry", "/api/studies"]:
        return "application/json", (indexed.A / (path[5:] + ".json")).read_bytes(), ""
    if path == "/api/suggest":
        return obj(indexed.search(q))
    if path in ["/api/expression", "/api/expression.tsv"]:
        values = indexed.query(args)
        return (
            obj(values)
            if not path.endswith(".tsv")
            else ("text/tab-separated-values", output_tsv(values), "HiMOHub_expression.tsv")
        )
    if path == "/api/catalog":
        return obj(
            dict(
                version=version,
                tables=list(meta.values()),
                gene_index=(R / "genome.sqlite").is_file(),
            )
        )
    if path == "/api/atlas-view":
        return obj(atlas_view(*atlas52.selection(args, records("atlas"))))
    if path == "/api/map":
        img, n = render(*[args.get(k, "") for k in ["lineage", "cluster", "mode", "local"]])
        return "image/png", img, str(n)
    if path in ["/api/table", "/api/download"]:
        if name not in meta:
            raise ValueError("Unknown table")
        rows = records(name)
        if name == "atlas" and any(key in args for key in ("clusters", "lineages", "mode")):
            ids = set(atlas52.selection(args, rows)[0])
            rows = [r for r in rows if int(r["id"]) in ids]
        for key in [
            "dx",
            "gene",
            "cluster",
            "signature",
            "lineage",
            "project",
            "disease_id",
            "tissue",
            "p",
        ]:
            if args.get(key):
                rows = [r for r in rows if r.get(key, "").casefold() == args[key].casefold()]
        if q:
            rows = [r for r in rows if q.casefold() in " ".join(r.values()).casefold()]
        if path.endswith("download"):
            return "text/tab-separated-values", output_tsv(rows), name + ".tsv"
        return obj(dict(release=version, provenance=meta[name], count=len(rows), rows=rows))
    if path in ["/api/ask", "/api/result"]:
        a = (
            discovery14.respond(q)
            or indexed.assistant(q)
            or recurrence.ask(q)
            or execute(q, args.get("module", ""))
        )
        return (
            obj(a)
            if path.endswith("ask")
            else (
                "text/tab-separated-values",
                output_tsv(a["evidence"]),
                "HiMOHub_" + a["route"] + ".tsv",
            )
        )
    raise KeyError("Unknown route")


# Explicit data products only. Never serve release directories or paper bundles.
DATA_EXPORTS = {
    "/maps/landscape.xlsx": "Program_landscape.xlsx",
    "/maps/Program_landscape.html": "Program_landscape.html",
    "/paper/Key_results.xlsx": "Key_results.xlsx",
    "/paper/Study_directory.xlsx": "Study_directory.xlsx",
    **{f"/latest/Results_{i}.xlsx": f"Results_{i}.xlsx" for i in range(15, 28)},
    **{f"/latest/Study_directory_{i}.xlsx": f"Study_directory_{i}.xlsx" for i in range(15, 18)},
    **{f"/latest/Panel_sources_{i}.tsv": f"Panel_sources_{i}.tsv" for i in range(18, 28)},
}
DATA_TYPES = {
    ".xlsx": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
    ".tsv": "text/tab-separated-values; charset=utf-8",
    ".html": "application/octet-stream",
}


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def send(self, status, body, mime="text/plain", extra=""):
        if isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(status)
        self.send_header(
            "Content-Type",
            mime + ("" if mime in ("image/png", "application/pdf") else ";charset=utf-8"),
        )
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Cache-Control", "no-store")
        self.send_header(
            "Content-Security-Policy",
            "default-src 'none'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; script-src 'self'; connect-src 'self'; base-uri 'none'; object-src 'none'; frame-ancestors 'none'; form-action 'none'",
        )
        if extra:
            if mime == "image/png":
                self.send_header("X-Profile-Count", extra)
            else:
                self.send_header("Content-Disposition", 'attachment; filename="' + extra + '"')
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if not re.fullmatch(
            r"(?:localhost|127[.]0[.]0[.]1):[0-9]{1,5}", self.headers.get("Host", "")
        ) or self.headers.get("Sec-Fetch-Site", "none") not in ["none", "same-origin"]:
            return self.send(403, "Use a local connection")
        if len(self.path) > 2000:
            return self.send(414, "Long request")
        try:
            s = urlsplit(self.path)
            if re.fullmatch(r"/maps/study_[0-9]{1,3}\.png", s.path):
                a = indexed.A / s.path.split("/")[-1]
                if a.is_file():
                    return self.send(200, a.read_bytes(), "image/png")
                return self.send(404, "Unavailable map")
            if s.path in DATA_EXPORTS:
                item = P.parent / "release" / DATA_EXPORTS[s.path]
                key = (
                    "HiMOHub_studies.xlsx" if s.path == "/paper/Study_directory.xlsx" else item.name
                )
                if not item.is_file():
                    return self.send(404, "File not available")
                with item.open("rb") as f:
                    self.send_response(200)
                    self.send_header("Content-Type", DATA_TYPES[item.suffix])
                    self.send_header("X-Content-Type-Options", "nosniff")
                    self.send_header("Cache-Control", "no-store")
                    self.send_header("Content-Disposition", 'attachment; filename="' + key + '"')
                    self.send_header("Content-Length", str(item.stat().st_size))
                    self.end_headers()
                    try:
                        shutil.copyfileobj(f, self.wfile, 1024 * 512)
                    except (BrokenPipeError, ConnectionResetError):
                        pass
                return
            if re.fullmatch(r"/feature15/[0-9]{1,5}_[a-f0-9]{16}\.npz", s.path):
                import json as _j

                key = s.path.split("/")[-1][:-4]
                root = P.parent / "intake"
                if (
                    key not in version16.supp
                    and _j.loads((root / "download_map.json").read_text()).get(key)
                    != "detail/" + key + ".npz"
                ):
                    return self.send(404, "File not in this release")
                item = (version16.R / "probes" if key in version16.supp else root / "detail") / (
                    key + ".npz"
                )
                if not item.is_file():
                    return self.send(404, "File not available")
                with item.open("rb") as f:
                    self.send_response(200)
                    self.send_header("Content-Type", "application/octet-stream")
                    self.send_header("X-Content-Type-Options", "nosniff")
                    self.send_header(
                        "Content-Disposition", 'attachment; filename="HiMOHub_' + key + '.npz"'
                    )
                    self.send_header("Content-Length", str(item.stat().st_size))
                    self.end_headers()
                    shutil.copyfileobj(f, self.wfile, 524288)
                return
            if s.path in self.server.assets:
                body, mime = self.server.assets[s.path]
                return self.send(200, body, mime)
            with self.server.throttle:
                args = {k: v[0] for k, v in parse_qs(s.query, max_num_fields=12).items()}
                mime, body, extra = handle(s.path, args)
                self.send(200, body, mime, extra)
        except KeyError:
            self.send(404, "Unavailable resource")
        except ValueError as e:
            self.send(400, str(e)[:120])
        except (BrokenPipeError, ConnectionResetError):
            pass


def serve(port=8765):
    with ThreadingHTTPServer(("127.0.0.1", port), Handler) as server:
        server.assets = {
            k: ((P / "public" / fn).read_bytes(), mime)
            for k, fn, mime in [
                ("/", "index.html", "text/html"),
                ("/app.js", "app.js", "text/javascript"),
                ("/style.css", "style.css", "text/css"),
            ]
        }
        for fn in [
            "atlas52.js",
            "atlas52.css",
            "origin27.js",
            "origin27.css",
            "reader20.js",
            "style20.css",
            "guide18.js",
            "style18.css",
            "study17.js",
            "style17.css",
            "study16.js",
            "style16.css",
            "study15.js",
            "exports15.js",
            "style15.css",
            "workspace.js",
            "workspace.css",
            "single14.js",
            "single14.css",
            "assay14.js",
            "assay14.css",
            "anatomy.png",
        ]:
            a = P / "public" / fn
            if a.exists():
                server.assets["/" + fn] = (
                    a.read_bytes(),
                    {"png": "image/png", "css": "text/css", "js": "text/javascript"}[
                        fn.split(".")[-1]
                    ],
                )
        wheel = P.parent / "release" / "Atlas_clusters_19.html"
        if wheel.exists():
            markup, code = wheel.read_text().split("<script>", 1)
            code, tail = code.split("</script>", 1)
            markup = markup.replace("script-src 'unsafe-inline'", "script-src 'self'")
            server.assets["/atlas-clusters"] = (
                (markup + '<script src="/wheel19.js"></script>' + tail).encode(),
                "text/html",
            )
            server.assets["/wheel19.js"] = (code.encode(), "text/javascript")
        server.throttle = threading.BoundedSemaphore(4)
        print("http://127.0.0.1:" + str(server.server_port) + "/", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=8765)
    serve(ap.parse_args().port)
