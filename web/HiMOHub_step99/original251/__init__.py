"""Exact access to selected assay design records, independent of gene mappings."""

from contextlib import closing
from functools import lru_cache
from pathlib import Path
import hashlib, json, re, sqlite3, subprocess

D = Path(__file__).resolve().parent
W = D.parents[1]
FILE = D / "original251.sqlite"
MANIFEST = json.loads((D / "manifest.json").read_text())
CARDS = MANIFEST["cards"]
SIZE = 20


def registry(d):
    card = CARDS.get(str(d.get("idx", "")))
    if not card or card["key"] != d.get("key"):
        raise ValueError("Choose an indexed matrix for probe lookup.")
    return card


@lru_cache(1)
def verified(stamp):
    with FILE.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != MANIFEST["sha256"]:
            raise ValueError("Probe lookup index has changed.")
    return True


def read_only():
    stat = FILE.stat()
    verified((stat.st_ino, stat.st_mtime_ns, stat.st_size))
    db = sqlite3.connect(FILE.as_uri() + "?mode=ro&immutable=1", uri=True)
    db.row_factory = sqlite3.Row
    return db


def query(d):
    card = registry(d)
    idx = card["idx"]
    term = str(d.get("term", "")).strip()
    field = d.get("field", "") or "any"
    scope = d.get("scope", "") or "all"
    kind = d.get("kind", "")
    pos = str(d.get("offset", 0))
    if not re.fullmatch("[0-9]{1,6}", pos) or int(pos) % SIZE:
        raise ValueError("Choose a valid results page.")
    offset = int(pos)
    if not term.isprintable() or len(term) > 128:
        raise ValueError("Use a single identifier of up to 128 characters.")
    if field != "any" and field not in card["fields"]:
        raise ValueError("This search field does not apply to the selected matrix.")
    if scope != "all" and scope not in card["scopes"]:
        raise ValueError("Choose an available probe design group.")
    if kind and kind not in card["kinds"]:
        raise ValueError("Choose a listed probe type.")
    if field != "any" and not term:
        raise ValueError("Enter an exact value for this field.")
    token = term.upper()
    args = {
        "i": idx,
        "term": token,
        "field": field,
        "scope": scope,
        "kind": kind,
        "limit": SIZE,
        "offset": offset,
    }
    criteria = "p.idx=:i"
    if scope != "all":
        criteria += " AND p.scope=:scope"
    if kind:
        criteria += " AND p.kind=:kind"
    linked = ""
    if term:
        match = "w.idx=:i AND w.token=:term"
        if field != "any":
            match += " AND w.field=:field"
        keys = "SELECT DISTINCT w.pos FROM words w WHERE " + match
        linked = " AND p.pos IN (" + keys + ")"
    with closing(read_only()) as db:
        if not term and (not kind or scope == "all"):
            n = card["kinds"][kind] if kind else card["scopes"].get(scope, card["total"])
        elif term and not kind and scope == "all":
            n = db.execute("SELECT count(*) FROM (" + keys + ")", args).fetchone()[0]
        else:
            n = db.execute(
                "SELECT count(*) FROM probes p WHERE " + criteria + linked, args
            ).fetchone()[0]
        if offset and offset >= n:
            raise ValueError("The requested page is outside these results.")
        rows = []
        if n:
            got = db.execute(
                "SELECT p.* FROM probes p WHERE "
                + criteria
                + linked
                + " ORDER BY p.pos LIMIT :limit OFFSET :offset",
                args,
            )
            for row in got:
                p = dict(row)
                p.pop("idx")
                p["matched"] = (
                    [
                        t[0]
                        for t in db.execute(
                            "SELECT w.field FROM words w WHERE " + match + " AND w.pos=:pos",
                            {**args, "pos": p["pos"]},
                        )
                    ]
                    if term
                    else []
                )
                rows.append(p)
    return dict(
        meta=card,
        term=term,
        field=field,
        scope=scope,
        kind=kind,
        n=n,
        offset=offset,
        limit=SIZE,
        rows=rows,
    )


def install(bulk):
    if getattr(bulk, "original251", False):
        return
    previous = bulk.query

    def lookup(d):
        if d.get("view") != "original251":
            return previous(d)
        card = registry(d)
        _, key, info = bulk.resolve(d)
        if (
            key != card["key"]
            or info.get("measured") != card["total"]
            or info.get("project") != card["project"]
            or info.get("targets_named") != card["counts"]["targets"]
        ):
            raise ValueError("The probe index does not match this matrix.")
        return query(d)

    bulk.query = lookup
    bulk.original251 = True


def once(s, a, b):
    if s.count(a) != 1:
        raise ValueError("Changed expression interface " + a[:35])
    return s.replace(a, b)


def js(s):
    if "function lookup251(" in s:
        return s
    code = (D / "lookup251.js").read_text()
    lookup = {
        r["key"]: {k: r[k] for k in ("platform", "kinds", "scopes", "total")}
        for r in CARDS.values()
    }
    code = once(
        code, "__LOOKUP_DATA__", json.dumps(lookup, ensure_ascii=True, separators=(",", ":"))
    )
    s = once(s, "let pick111=null", "let pick111=null\n" + code)
    s = once(s, "async function open(key){", "async function open(key){\n  state251=null")
    s = once(
        s,
        "['expression','Expression & correlation'],...",
        "['expression','Expression & correlation'],...(catalog251[k]?[['original251','Probe lookup']]:[]),...",
    )
    s = once(
        s,
        "  if(tab==='pca'){",
        "  if(tab==='original251'&&catalog251[k]){lookup251(body);return}\n  if(tab==='pca'){",
    )
    s = once(
        s,
        "if(m.units.includes('QC only'))root.querySelector",
        "if(catalog251[k])root.querySelector('[data-panel=original251]').style.fontWeight='700'\n   if(m.units.includes('QC only'))root.querySelector",
    )
    s = once(
        s,
        "     if(pair)$('figure').innerHTML=chart(",
        "     if(!score&&catalog251[k]&&state251?.selected===gene&&state251.key===k)context251($('draw'))\n     if(pair)$('figure').innerHTML=chart(",
    )
    s = once(
        s,
        "if(ticket===seq)$('draw').innerHTML=err(e)",
        "if(ticket===seq){$('draw').innerHTML=err(e);if(catalog251[k]&&!score)for(const q of new Set([gene,second].filter(Boolean)))offer251($('draw'),q)}",
    )
    return s


def build(out, src=None):
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=True)
    if src is None:
        source = next(
            W / ("HiMOHub_step" + v) / "public/bk31.js"
            for v in ("248", "109")
            if (W / ("HiMOHub_step" + v) / "public/bk31.js").is_file()
        )
    else:
        source = Path(src)
    code = js(source.read_text())
    subprocess.run(["node", "--check", "-"], input=code, text=True, check=True)
    (dest / "bk31.js").write_text(code)
