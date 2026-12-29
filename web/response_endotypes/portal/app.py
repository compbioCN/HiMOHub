"""Read-only V28 endpoints, embedding the V27 server without editing its files."""

from pathlib import Path
import sys, io, hashlib, csv, re, json, argparse, shutil, functools
from urllib.parse import urlsplit, parse_qs

sys.dont_write_bytecode = True
P = Path(__file__).resolve().parent
R = P.parent
sys.path.insert(0, str(R.parent / "cellular_landscape/portal"))
import app as v27
from scipy import stats
import numpy as np

CAT = json.loads((P / "catalog.json").read_text())
FILES = ["MSCCR_replay.zip", "Results_28.xlsx"]
MIME = {
    ".zip": "application/zip",
    ".xlsx": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
}
STATIC = {
    "/validation28": ("index.html", "text/html"),
    "/validation28/": ("index.html", "text/html"),
    "/validation28/app.js": ("app.js", "text/javascript"),
    "/validation28/style.css": ("style.css", "text/css"),
}


def verified(k):
    spec = CAT[k]
    f = R / spec["area"] / "public" / (k + ".tsv")
    if f.resolve() != f:
        raise KeyError
    data = f.read_bytes()
    if hashlib.sha256(data).hexdigest() != spec["digest"]:
        raise KeyError
    return data


@functools.lru_cache(100)
def table(k):
    raw = verified(k)
    d = list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))
    if len(d) != CAT[k]["count"]:
        raise KeyError
    return d


def listed(path):
    return path.resolve() == path and path.is_file()


def catalog():
    return dict(
        tables=CAT,
        figures=[],
        files=[i for i in FILES if listed(R / "release" / i)],
        programs=sorted(
            j["program"] for j in table("Module28_screen") if j["partition"] == "Validation"
        ),
    )


def query(q, download=False):
    k = q["name"]
    spec = CAT[k]
    rows = table(k)
    field = q.get("field", "")
    val = q.get("value", "")
    needle = q.get("q", "").strip().casefold()
    if field and field not in spec["fields"]:
        raise KeyError
    if not val and not needle and download:
        return verified(k)
    if field and val:
        rows = [r for r in rows if r[field] == val]
    if needle:
        rows = [r for r in rows if needle in " ".join(r.values()).casefold()]
    if download:
        s = io.StringIO()
        w = csv.DictWriter(s, fieldnames=spec["fields"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        return s.getvalue()
    size = 30
    page = max(1, min((len(rows) + size - 1) // size, int(q.get("page", 1))))
    opts = {}
    for col in spec["fields"]:
        if col not in (
            "fold",
            "diagnosis",
            "reference",
            "model",
            "scope",
            "family",
            "first",
            "second",
            "version",
            "split",
            "kind",
            "test",
            "branch",
            "program",
            "partner",
            "tissue",
            "mode",
            "partition",
            "stage",
            "axis",
            "panel",
            "study",
            "context",
            "disease",
            "site",
            "dx",
            "project",
            "arm",
            "treatment",
            "lineage",
            "source",
            "assay",
            "groups",
            "group",
            "comparator",
            "score",
        ):
            continue
        vals = sorted(set(r[col] for r in table(k)) - set([""]))
        if 1 < len(vals) <= 120:
            opts[col] = vals
    return dict(
        name=k,
        fields=spec["fields"],
        page=page,
        pages=max(1, (len(rows) + size - 1) // size),
        matches=len(rows),
        options=opts,
        rows=rows[(page - 1) * size : page * size],
    )


@functools.lru_cache(24)
def recompute(omit):
    allowed = {j["source"] for j in table("Module28_index") if j["fold"] == "Held out"}
    if omit and omit not in allowed:
        raise KeyError
    studies = table("Module28_study")
    out = []
    for k in catalog()["programs"]:
        s = [
            r
            for r in studies
            if r["fold"] == "Held out" and r["program"] == k and r["source"] != omit
        ]
        y = np.array([float(r["mean_r"]) for r in s])
        n = len(y)
        m = y.mean()
        se = stats.sem(y)
        w = se * stats.t.ppf(0.975, n - 1)
        p = 2 * stats.t.sf(abs(m) / se, n - 1) if n >= 4 else 1.0
        out.append(
            dict(
                program=k,
                sources=n,
                records=sum(int(r["n"]) for r in s),
                mean=m,
                low=m - w,
                high=m + w,
                p=p,
                ok=n >= 4,
                points=s,
            )
        )
    q = stats.false_discovery_control(np.array([r["p"] for r in out]))
    for i, r in enumerate(out):
        r["q"] = q[i]
    return {r["program"]: r for r in out}


def calculate(query, tsv=False):
    k = query.get("program", "IFN response")
    omit = query.get("omit", "")
    full = recompute("")[k]
    if omit and omit not in {r["source"] for r in full["points"]}:
        raise KeyError
    res = recompute(omit)[k]
    if tsv:
        return v27.output_tsv(
            [
                dict(
                    program=k,
                    omit=omit,
                    **{k: v for k, v in res.items() if k not in ("points", "program")},
                )
            ]
        )
    return {
        **res,
        "omit": omit,
        "choices": [i["source"] for i in full["points"]],
        "hypotheses": len(recompute("")),
    }


class Handler28(v27.Handler):
    def send(self, status, body, mime="text/plain", extra=""):
        if mime == "text/html" and urlsplit(self.path).path == "/":
            body = body.replace(
                b'<a href="#home">Home</a>',
                b'<a href="#home">Home</a><a href="/validation28" style="color:#baf6dc;font-weight:700">Validation</a>',
                1,
            )
        return super().send(status, body, mime, extra)

    def export(self, f):
        if f.suffix not in MIME or not listed(f):
            raise KeyError
        with f.open("rb") as stream:
            self.send_response(200)
            self.send_header("Content-Type", MIME[f.suffix])
            self.send_header("Content-Length", str(f.stat().st_size))
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Disposition", 'attachment; filename="' + f.name + '"')
            self.end_headers()
            shutil.copyfileobj(stream, self.wfile, 1 << 20)

    def do_GET(self):
        if not re.fullmatch(
            r"(?:localhost|127[.]0[.]0[.]1):[0-9]{1,5}", self.headers.get("Host", "")
        ) or self.headers.get("Sec-Fetch-Site", "none") not in ["none", "same-origin"]:
            return self.send(403, "Use a local connection")
        if len(self.path) > 2000:
            return self.send(414, "Long request")
        try:
            u = urlsplit(self.path)
            path = u.path
            if path in STATIC:
                fn, mime = STATIC[path]
                return self.send(200, (P / fn).read_bytes(), mime)
            if path.startswith(("/latest/", "/release/")) and path.split("/", 2)[-1] in FILES:
                return self.export(R / "release" / path.split("/")[-1])
            if path.startswith("/api/validation28"):
                with self.server.throttle:
                    params = {k: v[0] for k, v in parse_qs(u.query, max_num_fields=10).items()}
                    if path == "/api/validation28":
                        out = catalog()
                    elif path == "/api/validation28/table":
                        out = query(params)
                    elif path == "/api/validation28/table.tsv":
                        return self.send(
                            200,
                            query(params, True),
                            "text/tab-separated-values",
                            params["name"] + ".tsv",
                        )
                    elif path == "/api/validation28/recalculate":
                        out = calculate(params)
                    elif path == "/api/validation28/recalculate.tsv":
                        return self.send(
                            200,
                            calculate(params, True),
                            "text/tab-separated-values",
                            "HiMOHub28_recalculation.tsv",
                        )
                    else:
                        raise KeyError
                return self.send(200, json.dumps(out, allow_nan=False), "application/json")
            return super().do_GET()
        except (BrokenPipeError, ConnectionResetError):
            pass
        except (KeyError, FileNotFoundError):
            self.send(404, "Unavailable resource")
        except ValueError:
            self.send(400, "Invalid parameters")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=18778)
    # V27 builds assets relative to its own path. Only the in-process request class changes.
    v27.serve.__globals__["Handler"] = Handler28
    v27.serve(ap.parse_args().port)
