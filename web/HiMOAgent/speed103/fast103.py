"""Reduce legacy script loading. Only the public, unfiltered coverage index can get a versioned URL."""

from pathlib import Path
from threading import Lock
from urllib.parse import urlsplit, parse_qs
import re
import subprocess

HERE = Path(__file__).resolve().parent
COVERAGE = ("/api/mx31", "view=coverage")
TOKEN = re.compile(r"view=coverage&v69=([0-9a-f]{24})")
# Same set as perf70.OMIT. Whitelist only known parser-inserted static tags.
LEGACY = frozenset(
    "study15 exports15 study16 study17 assay14 plots partners30 launch31 clinical42 metadata44 view44 study44 matrix44 replication48 tools46".split()
)
OMIT = {
    "/research": LEGACY,
    "/gene": LEGACY - {"exports15", "plots", "partners30"},
    "/analysis": LEGACY - {"study44", "tools46"},
}
TAG = re.compile(rb'<script src="/v30/([a-zA-Z0-9]+)\.js\?v69=[0-9a-f]{24}"></script>')


def build(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    src = (HERE.parents[1] / "tissue_queries/public/mx31.js").read_text()
    old = " const c=await read('coverage'),assays="
    new = """ const tag103=document.querySelector('meta[name="coverage103"]')?.content
 const version103=/^[0-9a-f]{24}$/.test(tag103||'')?{v69:tag103}:{}
 const c=await read('coverage',version103),assays="""
    if src.count(old) != 1:
        raise ValueError("Coverage loader changed")
    body = src.replace(old, new)
    subprocess.run(["node", "--check", "-"], input=body, text=True, check=True)
    p = out / "mx31.js"
    if p.exists() and p.read_text() == body:
        return
    tmp = p.with_suffix(".tmp.js")
    tmp.write_text(body)
    tmp.replace(p)


def install(release, visible):
    from web69 import deliver, object_data, encode

    if getattr(release, "_speed103", False):
        return
    previous_html, previous_handle = release.versioned, release.handle
    lock = Lock()

    def coverage():
        item = release.summaries.get(COVERAGE)
        if item is not None:
            return item
        with lock:
            item = release.summaries.get(COVERAGE)
            if item is not None:
                return item
            # Same public population and encoding as Handler30. No URL fields enter the data source.
            import service_mx31

            index = service_mx31.query({"view": "coverage"})
            status = {k: v for k, v in index["status"].items() if int(k) in visible}
            return release.summaries.setdefault(
                COVERAGE, object_data(encode({**index, "status": status}))
            )

    def html(h, body):
        data = previous_html(h, body)
        u = urlsplit(h.path)
        skip = OMIT.get(u.path)
        if not skip:
            return data
        data = TAG.sub(lambda m: b"" if m[1].decode() in skip else m[0], data)
        if (
            u.path == "/analysis"
            and parse_qs(u.query, keep_blank_values=True).get("tool", [""])[0] != "tissue"
        ):
            # Keep the HTML uncached. The URL used by this page changes with public index bytes.
            digest = coverage()[2][3:-1].encode("ascii")
            data = data.replace(
                b"</head>", b'<meta name="coverage103" content="' + digest + b'"></head>', 1
            )
        return data

    def handle(h, u):
        m = TOKEN.fullmatch(u.query) if u.path == COVERAGE[0] else None
        if not m:
            return previous_handle(h, u)
        # web69.deliver requires an exact match to emit immutable. An old link gets no-cache.
        deliver(h, coverage(), "application/json", "v69=" + m[1])
        return True

    release.versioned = html
    release.handle = handle
    release._speed103 = True


if __name__ == "__main__":
    build(HERE / "public")
