"""Exact, reviewed human RNA aliases for the public lookup only."""

from functools import wraps
import json
from pathlib import Path
from urllib.parse import quote

D = Path(__file__).resolve().parent
SOURCE = (D / "symbols.json").read_text().strip()
TABLE = json.loads(SOURCE)
ALIASES = TABLE["alias"]
CHOICES = {term: row for row in TABLE["groups"] for term in row["terms"]}
TARGETS = (
    set(ALIASES.values())
    | {g for row in TABLE["groups"] for g in row["genes"]}
    | {row["other"] for row in TABLE["groups"] if "other" in row}
)
DASH = str.maketrans(
    {**{i: i - 0xFEE0 for i in range(0xFF01, 0xFF5F)}, **{ord(x): "-" for x in "‐‑‒–−"}, 0x3000: 32}
)


def choices(key):
    group = CHOICES[key]
    title, genes = group["title"], group["genes"]
    rows = []

    def add(label, meta, gene):
        rows.append(dict(label=label, meta=meta, url="/gene?gene=" + quote(gene, safe="")))

    subunits = group["kind"] == "subunits"
    if subunits:
        add(" + ".join(genes), "Two transcripts", ",".join(genes))
    for gene in genes:
        add(gene, title + (" subunit" if subunits else ""), gene)
    if "other" in group:
        add(group["other"], "Shared alias", group["other"])
    if len(rows) > 8:
        rows = rows[:7]
        add("See all " + str(len(genes)) + " genes", title, key)
    return rows


def install(release):
    previous = release.search
    if getattr(previous, "_aliases373", False):
        return
    if (set(ALIASES) | set(CHOICES)) & release.gene or not TARGETS <= release.gene:
        raise ValueError("Refresh the exact gene index before changing the atlas.")

    @wraps(previous)
    def search(q):
        if isinstance(q, str) and len(q) <= 55:
            key = q.strip().translate(DASH).upper()
            if key in ALIASES:
                gene = ALIASES[key]
                return [dict(label=gene, meta="Gene · " + key, url="/gene?gene=" + gene)]
            if key in CHOICES:
                return choices(key)
            if key != q.strip().upper() and (
                key in release.gene or any(rx.fullmatch(key) for rx, _ in release.aliases)
            ):
                return previous(key)
        return previous(q)

    search._aliases373 = True
    release.search = search


def server_patch(src, once):
    anchor = "class Handler30(v29.Handler29):"
    return once(src, anchor, "import aliases373\naliases373.install(release69)\n" + anchor)


def one(s, a, b):
    if s.count(a) != 1:
        raise ValueError("S373 expected one occurrence of " + a[:64])
    return s.replace(a, b)


def catalog(s):
    tag = "function symbolList86(value){"
    terms = (D / "terms.js").read_text().replace("/* SYMBOLS */", SOURCE)
    s = one(s, tag, terms + tag)
    # Show aliases in a multi-gene list without replacing the native index
    # (in particular, leave all existing prefix and disease hits untouched).
    s = one(
        s,
        "genes.every(g=>geneHit(cached(g),g))",
        "genes.every(g=>canonical373.has(g)||geneHit(cached(g),g))",
    )
    anchor = "   const knownList=mode==='gene'&&list170(q)"
    s = one(
        s,
        anchor,
        "   if(mode==='gene'&&group373(q))return display(options373(group373(q),q))\n" + anchor,
    )
    anchor = "   const knownList=list170(v)"
    return one(
        s,
        anchor,
        "   if(group373(v)){t.focus();display(options373(group373(v),v));return}\n" + anchor,
    )


def gene(s):
    anchor = " const g=clean(par.get('gene')||''),view=par.get('view')||'dot'"
    s = one(
        s,
        anchor,
        """ const initial373=par.get('gene')||''
 const g=resolve373(initial373)?'':clean(initial373),view=par.get('view')||'dot'""",
    )
    anchor = " const out=$('#out'),symbols=f.elements.gene"
    s = one(s, anchor, anchor + "\n if(!g&&initial373)symbols.value=initial373")
    anchor = " let restored328=false"
    s = one(s, anchor, (D / "picker.js").read_text() + anchor)
    anchor = "  if(restored328)current.gene=g"
    s = one(s, anchor, anchor + "\n  if(show373()&&!restored328)current.gene=''")
    return one(
        s,
        "  if(!d.gene){symbols.focus();return}",
        "  if(show373()){picker373.querySelector('button')?.focus();return}\n  if(!d.gene){symbols.focus();return}",
    )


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
