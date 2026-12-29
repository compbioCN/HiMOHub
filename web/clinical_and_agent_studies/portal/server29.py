"""Local analytics and reproducible, bounded four-role tool use."""

import sys, os, json, argparse, threading, importlib.util, re, hashlib, csv, io
from pathlib import Path
from urllib.parse import urlsplit, parse_qs

P = Path(__file__).resolve().parent
W = P.parent
spec = importlib.util.spec_from_file_location("v28", W.parent / "response_endotypes/portal/app.py")
v28 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v28)
v27 = v28.v27
sys.path.insert(0, str(W / "agents29"))
import engine29, science

lock = threading.BoundedSemaphore(2)
static = {
    "/agent": ("index.html", "text/html"),
    "/agent/": ("index.html", "text/html"),
    "/agent/app.js": ("app.js", "text/javascript"),
    "/agent/app.css": ("app.css", "text/css"),
}
downloads = ["Results_29.xlsx", "Benchmark29.zip"]
projects = json.loads((v27.indexed.A / "studies.json").read_text())
assert len(projects) == 260 and sum(p["n"] for p in projects) == 23031807
registry = [
    dict(
        key="sc_" + str(p["id"]),
        project=p["project"],
        assay="sc/snRNA",
        name=f"{p['n']:,} profiles",
    )
    for p in projects
] + [{k: r[k] for k in ("key", "project", "assay", "name")} for r in v27.mol14.allrows]
idx = {r["key"]: r for r in registry}
assert len(idx) == len(registry)


def files():
    return {
        f.stem: f
        for a in ["biology29", "clinical29", "review"]
        for f in (W / a / "public").glob("*.tsv")
        if re.fullmatch("[A-Za-z0-9_]+", f.stem) and v28.listed(f)
    }


def inspect(d):
    k = d["key"]
    q = d.get("q", "")
    entry = idx[k]
    if k.startswith("sc_"):
        rows = v27.indexed.query(dict(gene=q, level="project", project=entry["project"]))
        return dict(
            data=dict(
                entry,
                method="Named profiles grouped by lineage",
                scale="Mean expression among measured profiles",
            ),
            count=len(rows),
            rows=rows,
        )
    a = v27.mol14.query(dict(key=k, q=q, offset=max(0, min(10000000, int(d.get("offset", 0))))))
    a.pop("preview", None)
    return a


def local(req):
    h = req.headers.get("Host", "")
    return (
        h
        in ("localhost:" + str(req.server.server_port), "127.0.0.1:" + str(req.server.server_port))
        and req.headers.get("Sec-Fetch-Site", "none") in ("none", "same-origin")
        and req.headers.get("Origin", "http://" + h) == "http://" + h
    )


def version():
    return hashlib.sha256((W / "review/agent_lock.sha256").read_bytes()).hexdigest()[:16]


class Handler29(v28.Handler28):
    def send(self, status, body, mime="text/plain", extra=""):
        if mime == "text/html" and urlsplit(self.path).path == "/":
            body = (
                body.replace(
                    b'href="#agent" class="run">Query tools', b'href="/agent" class="run">HiMOAgent'
                )
                .replace(b"Research release 27", b"HiMOHub 29")
                .replace(b'<a href="#docs">', b'<a href="#agent">Tools</a><a href="#docs">')
            )
        return super().send(status, body, mime, extra)

    def js(self, d):
        self.send(200, json.dumps(d, ensure_ascii=False, allow_nan=False), "application/json")

    def do_POST(self):
        self.close_connection = True
        if not local(self):
            return self.send(403, "Local requests only")
        if self.path not in ["/api/agent29", "/api/replay29"]:
            return self.send(404, "Unknown request")
        if self.headers.get_content_type() != "application/json" or self.headers.get(
            "Transfer-Encoding"
        ):
            return self.send(415, "JSON required")
        try:
            size = int(self.headers.get("Content-Length", 0))
            if not 1 <= size <= 9000:
                return self.send(413, "Invalid length")
            self.connection.settimeout(8)
            x = json.loads(self.rfile.read(size))
            if not isinstance(x, dict):
                raise ValueError
            if not lock.acquire(False):
                return self.send(429, "Two tasks are active. Please try again shortly.")
            try:
                if self.path == "/api/replay29":
                    a, b = science.runplan(x["plan"])
                    out = dict(plan=a, results=b, trace=[], mode="replay", error="")
                else:
                    out = engine29.process(x["question"], x.get("mode", "team"))
                out.update(
                    version=version(), sources=[science.sources[r["tool"]] for r in out["plan"]]
                )
                self.js(out)
            finally:
                lock.release()
        except (BrokenPipeError, TimeoutError, ConnectionResetError):
            pass
        except (ValueError, KeyError, TypeError, AttributeError, RecursionError):
            self.send(400, "Check question, mode or plan")

    def do_GET(self):
        if not local(self):
            return self.send(403, "Local requests only")
        if len(self.path) > 2000:
            return self.send(414, "Long request")
        try:
            u = urlsplit(self.path)
            p = u.path
            if p in static:
                f, m = static[p]
                return self.send(200, (P / f).read_bytes(), m)
            if p.startswith("/latest/") and p[8:] in downloads:
                return self.export(W / "release" / p[8:])
            if p.startswith("/api/himo29/"):
                d = {k: v[0] for k, v in parse_qs(u.query, max_num_fields=7).items()}
                with self.server.throttle:
                    if p.endswith("/catalog") and p == "/api/himo29/catalog":
                        return self.js(
                            dict(
                                studies=registry,
                                programs=science.valid,
                                tables=list(sorted(files())),
                                files=[n for n in downloads if v28.listed(W / "release" / n)],
                                version=version(),
                            )
                        )
                    if p == "/api/himo29/plot":
                        return self.js(inspect(d))
                    if p in ["/api/himo29/table", "/api/himo29/table.tsv"]:
                        f = files()[d["key"]]
                        if p.endswith(".tsv"):
                            return self.send(
                                200, f.read_bytes(), "text/tab-separated-values", f.name
                            )
                        rows = list(csv.DictReader(f.open(), delimiter="\t"))
                        if d.get("q"):
                            rows = [
                                r
                                for r in rows
                                if d["q"].casefold() in " ".join(r.values()).casefold()
                            ]
                        off = max(0, int(d.get("offset", 0)))
                        return self.js(
                            dict(data=dict(name=f.stem), count=len(rows), rows=rows[off : off + 50])
                        )
                raise KeyError
            return super().do_GET()
        except (BrokenPipeError, ConnectionResetError):
            pass
        except (KeyError, FileNotFoundError):
            self.send(404, "Unknown dataset")
        except (ValueError, TypeError):
            self.send(400, "Check the gene symbol and data source.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=18779)
    v27.serve.__globals__["Handler"] = Handler29
    v27.serve(ap.parse_args().port)
