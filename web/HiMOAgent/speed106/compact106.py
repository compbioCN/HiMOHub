"""Load only annotation options at tissue page entry. Preserve the full catalogue on demand."""

from pathlib import Path
from urllib.parse import urlsplit, parse_qs
import gzip, re, json, subprocess

HERE = Path(__file__).resolve().parent
ROUTE = "/api/annotations106"
PUBLIC = "/api/browse30/catalog"
PARAMS = {"tool", "gene", "sites", "population", "level", "filter", "site81", "subt83", "from70"}


def build(out, source=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    src = Path(source) if source else HERE.parents[1] / "direction_quality/public/main.js"
    body = src.read_text()
    mark = " if(['/','/research','/program-compare'].includes(path)){"
    if body.count(mark) != 1 or body.count("if(cat?.rows)return") != 1:
        raise ValueError("Catalogue entry point changed")
    body = body.replace(mark, (HERE / "entry106.js").read_text() + mark)
    subprocess.run(["node", "--check", "-"], input=body, text=True, check=True)
    p = out / "main.js"
    if p.exists() and p.read_text() == body:
        return
    tmp = p.with_suffix(".tmp.js")
    tmp.write_text(body)
    tmp.replace(p)


def install(release):
    from web69 import deliver, object_data, encode

    if getattr(release, "_compact106", False):
        return
    previous_html, previous_handle = release.versioned, release.handle
    raw, old, etag = release.public[PUBLIC]
    # Reuse the exact release snapshot, never a separate annotation source.
    data = json.loads(raw)
    options = {k: data[k] for k in ("lineages", "subtypes")}
    if (
        not options["lineages"]
        or not options["subtypes"]
        or not set(options["subtypes"].values()) <= set(options["lineages"])
    ):
        raise ValueError("Tissue annotations changed")
    item = object_data(encode(options))
    version = item[2][3:-1].encode("ascii")
    # Keep identity bytes and their weak validator unchanged. Once per process only.
    packed = gzip.compress(raw, compresslevel=9, mtime=0)
    if len(packed) < len(old):
        release.public[PUBLIC] = (raw, packed, etag)

    def html(h, body):
        doc = previous_html(h, body)
        u = urlsplit(h.path)
        if u.path == "/analysis":
            args = parse_qs(u.query, keep_blank_values=True)
            if args.get("tool") == ["tissue"] and args.keys() <= PARAMS:
                doc = doc.replace(
                    b"</head>", b'<meta name="annotations106" content="' + version + b'"></head>', 1
                )
        return doc

    def handle(h, u):
        if u.path != ROUTE:
            return previous_handle(h, u)
        if not re.fullmatch(r"v69=[0-9a-f]{24}", u.query):
            h.send(400, "Invalid annotation catalogue version.")
            return True
        deliver(h, item, "application/json", u.query)
        return True

    release.versioned = html
    release.handle = handle
    release._compact106 = True


if __name__ == "__main__":
    build(HERE / "public")
