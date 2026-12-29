"""Preserve native mixed-case symbols from the existing atlas."""

from pathlib import Path
from functools import wraps
from urllib.parse import quote
import json

D = Path(__file__).resolve().parent


def mixed():
    return json.loads((D / "native.json").read_text())


def install(release):
    before = release.search
    if getattr(before, "_native378", False):
        return
    native = mixed()
    by_key = {g.upper(): g for g in release.gene}
    if len(by_key) != len(release.gene) or native != {k: g for k, g in by_key.items() if k != g}:
        raise ValueError("Refresh the case-sensitive atlas symbol lookup.")
    table = str.maketrans(
        {**{i: i - 0xFEE0 for i in range(0xFF01, 0xFF5F)}, **{ord(x): "-" for x in "‐‑‒–−"}}
    )

    @wraps(before)
    def search(q):
        if isinstance(q, str) and len(q) <= 55:
            g = native.get(q.strip().translate(table).upper())
            if g:
                hit = dict(label=g, meta="Gene", url="/gene?gene=" + quote(g, safe=""))
                return [hit] + [r for r in before(q) if r.get("url") != hit["url"]][:7]
        return before(q)

    search._native378 = True
    release.search = search


def server_patch(src, once):
    anchor = "class Handler30(v29.Handler29):"
    return once(src, anchor, "import exact378\nexact378.install(release69)\n" + anchor)


def replace(s, old, new, n=1):
    if s.count(old) != n:
        raise ValueError(("S378", old[:64], s.count(old)))
    return s.replace(old, new)


def catalog(s):
    names = (D / "native.json").read_text().strip()
    tag = "function symbolList86(value){"
    pre = (
        "const native378=" + names + "\n"
        "for(const [key,gene]of Object.entries(native378))exact71[key]=[gene]\n"
    )
    s = replace(s, tag, pre + tag)
    s = replace(
        s,
        "tokens.push(symbol);i+=used",
        "tokens.push(Object.hasOwn(native378,symbol)?native378[symbol]:symbol);i+=used",
    )
    # A native symbol still needs to pass the same complete-token checks
    # as the conventional uppercase symbols before combining it with a site.
    return replace(s, "/^[A-Z0-9_.-]{2,48}$/.test(gene)", "/^[A-Za-z0-9_.-]{2,48}$/.test(gene)", 3)


def gene(s):
    return replace(s, "/^[A-Z0-9_.-]{1,48}$/.test(x)", "/^[A-Za-z0-9_.-]{1,48}$/.test(x)", 2)


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    paths = {}
    for name, patch in [("main.js", gene), ("catalog.js", catalog)]:
        src = (
            Path(assets[name])
            if assets and name in assets
            else D / "inputs" / name
        )
        paths[name] = out / name
        paths[name].write_text(patch(src.read_text()))
    return paths
