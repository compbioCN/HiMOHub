"""Small public catalogue, version-aware transport and read-only program evidence."""

import gzip, json, hashlib, re
from urllib.parse import urlencode
from pathlib import Path
from urllib.parse import parse_qs
from functools import lru_cache
from collections import Counter

ROOT = Path(__file__).resolve().parent


def encode(data):
    return json.dumps(data, allow_nan=False, ensure_ascii=False, separators=(",", ":")).encode()


def object_data(body):
    # Weak validator covers encoded and identity representations.
    return (
        body,
        (gzip.compress(body, compresslevel=4, mtime=0) if len(body) > 900 else body),
        'W/"' + hashlib.sha256(body).hexdigest()[:24] + '"',
    )


@lru_cache(maxsize=128)
def asset(f, size, mtime):
    return object_data(f.read_bytes())


@lru_cache(maxsize=10)
def static_file(raw):
    return object_data(raw)


def deliver(handler, item, mime, query=""):
    raw, compressed, etag = item
    matches = etag in [s.strip() for s in handler.headers.get("If-None-Match", "").split(",")]
    enc = {}
    for k in handler.headers.get("Accept-Encoding", "").lower().split(","):
        name, _, value = k.partition(";")
        enc[name.strip()] = not re.fullmatch(r"\s*q\s*=\s*0(?:\.0+)?\s*", value)
    gz = enc.get("gzip", False) and len(compressed) < len(raw)
    body = compressed if gz else raw
    handler.send_response(304 if matches else 200)
    handler.send_header("ETag", etag)
    handler.send_header("Vary", "Accept-Encoding")
    immutable = query == "v69=" + etag[3:-1]
    policy = "private, max-age=604800, immutable" if immutable else "private, no-cache"
    handler.send_header("Cache-Control", policy)
    handler.send_header(
        "Content-Security-Policy",
        "default-src 'none'; frame-ancestors 'none'; base-uri 'none'; object-src 'none'",
    )
    handler.send_header("X-Content-Type-Options", "nosniff")
    handler.send_header("Referrer-Policy", "no-referrer")
    if not matches:
        handler.send_header(
            "Content-Type", mime + ("; charset=utf-8" if mime != "image/png" else "")
        )
        if gz:
            handler.send_header("Content-Encoding", "gzip")
        handler.send_header("Content-Length", str(len(body)))
    handler.end_headers()
    if not matches and handler.command != "HEAD":
        handler.wfile.write(body)


class Release:
    def __init__(self, cat, assets, types, symbols):
        self.assets = assets
        self.types = types
        counts = Counter(k for row in cat["rows"] for k in row["codes"])
        self.programs = json.loads((ROOT / "programs.json").read_bytes())
        self.sources = json.loads((ROOT / "sources.json").read_bytes())
        assert len(self.sources) == len(self.programs["rows"]) == 2629
        self.byprogram = {v["name"]: k for k, v in self.programs["programs"].items()}
        self.public = {}
        mini = dict(
            diseases=[dict(d, n=counts[d["disease_id"]]) for d in cat["diseases"]],
            systems=cat["systems"],
            profiles={"profiles": cat["profiles"]["profiles"]},
            projects=len(cat["studies"]),
            records=len(cat["rows"]),
            contexts=sorted({r["dx"] for r in self.programs["rows"]}),
        )
        self.public["/api/summary69"] = object_data(encode(mini))
        self.public["/api/browse30/catalog"] = object_data(encode(cat))
        self.public["/api/browse30/genes"] = object_data(encode(symbols))
        self.public["/api/programs69"] = object_data(encode(self.programs))
        self.gene = set(symbols)
        self.studies = {}
        for row in cat["rows"]:
            key = row["project"].split("/")[-1].upper()
            if key not in self.studies:
                self.studies[key] = []
            self.studies[key].append(row)
        self.accessions = sorted(self.studies)
        self.aliases = []
        self.catalog_only = {}
        self.summaries = {}

    def snapshot(self, h, u, data):
        # Only unfiltered, public, release-wide indexes. Do not cache query results.
        if (u.path, u.query) in (
            ("/api/mx31", "view=coverage"),
            ("/api/mx31", "view=index"),
            ("/api/sc30", "view=status"),
        ):
            key = (u.path, u.query)
            item = self.summaries.setdefault(key, object_data(encode(data)))
            return deliver(h, item, "application/json")
        return h.js(data)

    def search(self, q):
        q = q.strip().upper()
        if len(q) < 2 or len(q) > 55:
            return []
        mapped = next((name for rx, name in self.aliases if rx.fullmatch(q)), q)
        genes = [mapped] if mapped in self.gene else []
        access = []
        for k in self.accessions:
            if len(access) >= 5:
                break
            if k.startswith(q) or ("GSE" + q == k and q.isdigit()):
                r = self.studies[k]
                target = (
                    (
                        "/study?id=" + str(r[0]["sc"])
                        if r[0]["sc"] is not None
                        else "/assay?idx=" + str(r[0]["idx"])
                    )
                    if len(r) == 1
                    else "/datasets?q=" + k
                )
                access.append(
                    dict(label=k, meta=" / ".join(dict.fromkeys(x["assay"] for x in r)), url=target)
                )
        if not access or genes:
            if not genes or mapped == q:
                genes += sorted(x for x in self.gene if x.startswith(q) and x != mapped)[:5]
        out = [
            dict(label=g, meta="Gene" if mapped == q else "Gene · " + q, url="/gene?gene=" + g)
            for g in genes
        ]
        out += access
        out += [
            dict(label=r["name"], meta="Program", url="/program-compare?program=" + k)
            for k, r in self.programs["programs"].items()
            if q in r["name"].upper() or q == k
        ][:3]
        for k, title in self.catalog_only.items():
            if q in title.upper() or q == k:
                out.append(
                    dict(
                        label=title,
                        meta="Program",
                        url="/replication?" + urlencode(dict(tab="catalog", program=title)),
                    )
                )
        if re.fullmatch("PF[0-9]{3}", q):
            out.sort(key=lambda r: r["meta"] != "Program")
        return out[:8]

    def static(self, h, p):
        if (
            p in ("/style15.css", "/style16.css", "/style17.css", "/assay14.css", "/anatomy.png")
            and p in h.server.assets
        ):
            data, mime = h.server.assets[p]
            return static_file(data), mime
        if p != "/v30/workcalc47.js" and (p == "/atlas52.js" or p.startswith("/v30/")):
            f = self.assets.get("atlas52.js" if p == "/atlas52.js" else p[5:])
            if f and f.suffix in (".css", ".js", ".svg") and f.stat().st_size <= 2_000_000:
                info = f.stat()
                return asset(f, info.st_size, info.st_mtime_ns), self.types[f.suffix]

    def versioned(self, h, body):
        # The template remains uncached. Only byte-identical public assets may be reused.
        def version(match):
            entry = self.static(h, match[2].decode())
            if not entry:
                return match[0]
            return match[1] + match[2] + b"?v69=" + entry[0][2][3:-1].encode() + b'"'

        catalog_key = self.public["/api/browse30/catalog"][2][3:-1]
        body = body.replace(
            b"</head>", b'<meta name="catalog69" content="' + catalog_key.encode() + b'"></head>', 1
        )
        return re.sub(
            rb'((?:href|src)=")(/(?:v30/)?[a-zA-Z0-9_.-]+[.](?:js|css|svg))"', version, body
        )

    def handle(self, h, u):
        p = u.path
        if p == "/v30/workcalc47.js":
            return False
        if (p, u.query) in self.summaries:
            deliver(h, self.summaries[p, u.query], "application/json")
            return True
        if p in self.public:
            deliver(
                h,
                self.public[p],
                "application/json",
                u.query if p == "/api/browse30/catalog" else "",
            )
            return True
        if p == "/api/source69":
            args = parse_qs(u.query, max_num_fields=4)
            key = "|".join(args[k][0] for k in ("dx", "site", "program"))
            if key not in self.sources:
                raise KeyError()
            h.js(self.sources[key])
            return True
        if p == "/api/find69":
            q = parse_qs(u.query, max_num_fields=2).get("q", [""])[0]
            h.js(self.search(q))
            return True
        entry = self.static(h, p)
        if entry:
            deliver(h, *entry, u.query)
            return True
        return False
