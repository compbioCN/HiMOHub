"""Reduce homepage critical requests without changing the CSP, worker or API paths."""

import re
from urllib.parse import urlsplit
from functools import lru_cache
from web69 import deliver, object_data

# These inputs are versioned public assets, never a user-specified file or URL.
# Group only contiguous scripts with matching strictness and parser position.
BASE_CSS = "/style15.css /style16.css /style17.css /assay14.css".split() + [
    "/v30/" + k + ".css"
    for k in "site metadata44 matrix44 layout44 tools46 design47 replication48 nav50 map50 hub58 significance63".split()
]
SCRIPTS = {
    "header": "plot-frame61 significance63 saved63 nav58",
    "core": "palette37 box59 ui",
    "chat": "agent65 memory66 chat66",
    "start": "main map50",
}
# Split after site.css so the two small stylesheets can load in parallel.
# agent65.css stays separate because study-specific CSS may precede it.
PACKS = {
    "/v30/base70.css": BASE_CSS[:5],
    "/v30/hub70.css": BASE_CSS[5:],
    **{
        "/v30/" + key + "70.js": ["/v30/" + k + ".js" for k in seq.split()]
        for key, seq in SCRIPTS.items()
    },
}
# All other pages keep the legacy study modules. Home has its own route and
# follows normal links (full navigation) to studies. Both chat modes stay live.
OMIT = frozenset(
    "study15 exports15 study16 study17 assay14 plots partners30 launch31 clinical42 metadata44 view44 study44 matrix44 replication48 tools46".split()
)
SCRIPT = rb'<script src="%s\?v69=([a-f0-9]{24})"></script>'
STYLE = rb'<link rel="stylesheet" href="%s\?v69=([a-f0-9]{24})">'


def pattern(path, seq):
    t = STYLE if path.endswith(".css") else SCRIPT
    return re.compile(rb"\s*".join(t % re.escape(x.encode("ascii")) for x in seq))


MATCH = {name: pattern(name, seq) for name, seq in PACKS.items()}
SKIP = re.compile(
    rb'<script src="/v30/('
    + b"|".join(i.encode() for i in sorted(OMIT))
    + rb')\.js\?v69=[a-f0-9]{24}"></script>'
)


def digest(item):
    return item[2][3:-1].encode()


@lru_cache(maxsize=16)
def pack(css, parts):
    if css:
        # Relocating styles with relative URL references can break their resolution.
        if any(
            re.search(rb"@(?:charset|import|namespace)\b|url\s*\(", part, re.I) for part in parts
        ):
            return
        return object_data(b"\n".join(parts))
    if any(b"currentScript" in part or b"document.write" in part for part in parts):
        return
    return object_data(b"\n;\n".join(parts))


def install(release):
    if getattr(release, "_optimized70", False):
        return
    old_html = release.versioned
    old_handle = release.handle

    def compute(h, name, expected=None):
        seq = PACKS[name]
        files = [release.static(h, path) for path in seq]
        if not all(files):
            return
        if expected and tuple(digest(t[0]) for t in files) != expected:
            return
        return pack(name.endswith(".css"), tuple(f[0][0] for f in files))

    def versioned(h, body):
        html = old_html(h, body)
        page = urlsplit(h.path).path
        if page == "/":
            html = SKIP.sub(b"", html)
            # Preload the tiny catalogue. Early image transfers delay text and input.
            preload = (
                b'<link rel="preload" as="fetch" crossorigin="anonymous" href="/api/summary69">'
            )
            html = html.replace(b"</head>", preload + b"</head>", 1)
        for name, pattern in MATCH.items():
            m = pattern.search(html)
            if not m:
                continue
            item = compute(h, name, m.groups())
            if not item:
                continue
            url = name.encode() + b"?v69=" + digest(item)
            tag = (
                b'<link rel="stylesheet" href="' + url + b'">'
                if name.endswith(".css")
                else b'<script src="' + url + b'"></script>'
            )
            html = html[: m.start()] + tag + html[m.end() :]
        return html

    def handle(h, u):
        if u.path not in PACKS:
            return old_handle(h, u)
        item = compute(h, u.path)
        if not item:
            raise KeyError
        deliver(h, item, "text/css" if u.path.endswith(".css") else "text/javascript", u.query)
        return True

    release.versioned = versioned
    release.handle = handle
    release._optimized70 = True
