"""Native target IDs for additional small panels plus bounded metadata exports."""

from pathlib import Path
from functools import lru_cache
from contextlib import closing
import gzip, hashlib, json, re, subprocess
import original251 as prior
from . import book255

D = Path(__file__).resolve().parent
W = D.parents[1]
EXTRA = json.loads((D / "cards.json").read_text())
CARDS = {**prior.CARDS, **EXTRA}


@lru_cache(4)
def records(idx):
    card = EXTRA[idx]
    payload = (D / (idx + ".json.gz")).read_bytes()
    if hashlib.sha256(payload).hexdigest() != card["artifact_sha256"]:
        raise ValueError("The native probe archive has changed.")
    rows = json.loads(gzip.decompress(payload))
    if len(rows) != card["total"]:
        raise ValueError("The native probe archive is incomplete.")
    return rows


def matches(z):
    card = z["meta"]
    word = z["term"].upper()
    field = z["field"]
    pool = z["kind"]
    fields = card["fields"] if field == "any" else [field]
    for row in records(str(card["idx"])):
        if pool and (row.get("pool") or "unlisted") != pool:
            continue
        hits = [f for f in fields if row[f].upper() == word] if word else []
        if not word or hits:
            yield dict(row, matched=hits)


def search(d):
    idx = str(d.get("idx", ""))
    card = EXTRA.get(idx)
    if not card or card["key"] != d.get("key"):
        raise ValueError("Choose the matching original probe matrix.")
    term = str(d.get("term", "")).strip()
    field = d.get("field", "") or "any"
    pool = d.get("kind", "")
    scope = d.get("scope", "") or "all"
    pos = str(d.get("offset", "0"))
    if not re.fullmatch("[0-9]{1,6}", pos) or int(pos) % prior.SIZE:
        raise ValueError("Choose a valid lookup page.")
    offset = int(pos)
    if not term.isprintable() or len(term) > 128:
        raise ValueError("Use one identifier up to 128 characters.")
    if field != "any" and (not term or field not in card["fields"]):
        raise ValueError("Choose an available search field and enter an identifier.")
    if scope != "all" or (pool and pool not in card["kinds"]):
        raise ValueError("Choose an available filter for this matrix.")
    z = dict(
        meta=card, term=term, field=field, kind=pool, scope="all", offset=offset, limit=prior.SIZE
    )
    n = 0
    page = []
    for n, row in enumerate(matches(z), 1):
        if offset < n <= offset + prior.SIZE:
            page.append(row)
    if offset and offset >= n:
        raise ValueError("Choose a page within these results.")
    return dict(z, n=n, rows=page)


def legacy_matches(z):
    # The same validated word index as probe browser, streamed without paginating or copying its DB.
    args = dict(
        idx=z["meta"]["idx"],
        token=z["term"].upper(),
        kind=z["kind"],
        scope=z["scope"],
        field=z["field"],
    )
    tests = ["p.idx=:idx"]
    if z["scope"] != "all":
        tests.append("p.scope=:scope")
    if z["kind"]:
        tests.append("p.kind=:kind")
    if z["term"]:
        predicate = "w.idx=:idx AND w.token=:token"
        if z["field"] != "any":
            predicate += " AND w.field=:field"
        tests.append("p.pos IN (SELECT w.pos FROM words w WHERE " + predicate + ")")
        extra = (
            "(SELECT group_concat(w.field) FROM words w WHERE " + predicate + " AND w.pos=p.pos)"
        )
    else:
        extra = "''"
    sql = (
        "SELECT p.*,"
        + extra
        + " AS hits FROM probes p WHERE "
        + " AND ".join(tests)
        + " ORDER BY p.pos"
    )
    with closing(prior.read_only()) as db:
        for rec in db.execute(sql, args):
            obj = dict(rec)
            obj.pop("idx")
            hits = obj.pop("hits")
            obj["matched"] = sorted(hits.split(",")) if hits else []
            yield obj


def workbook(z):
    m = z["meta"]
    rows = matches(z) if str(m["idx"]) in EXTRA else legacy_matches(z)
    name = (
        "HiMOHub-"
        + m["project"].split("/")[-1]
        + "-"
        + m["platform"]
        + "-"
        + str(z["n"])
        + "-probes.xlsx"
    )
    return name, book255.MIME, book255.stream(z, rows)


def install(bulk):
    if getattr(bulk, "assay255", False):
        return
    if not getattr(bulk, "original251", False):
        raise RuntimeError("Install original251 before assay255.")
    prev_query, prev_download = bulk.query, bulk.download

    def query(d):
        idx = str(d.get("idx", ""))
        if d.get("view") != "original251" or idx not in EXTRA:
            return prev_query(d)
        card = EXTRA[idx]
        if card["key"] != d.get("key"):
            raise ValueError("Choose the original target matrix.")
        _, key, meta = bulk.resolve(d)
        if (
            key != card["key"]
            or meta.get("project") != card["project"]
            or meta.get("measured") != card["total"]
            or meta.get("targets_named") != card["counts"]["targets"]
        ):
            raise ValueError("The probe records do not match the selected matrix.")
        return search(d)

    def download(d):
        if d.get("view") != "original251":
            return prev_download(d)
        return workbook(query(d))

    bulk.query = query
    bulk.download = download
    bulk.assay255 = True


def js(s):
    if "const panels255=" in s:
        return s
    from .edits255 import EDITS as edits

    cards = {
        m["key"]: {k: m[k] for k in ("platform", "kinds", "scopes", "total", "fields", "examples")}
        for m in EXTRA.values()
    }
    for a, b in edits:
        s = prior.once(s, a, b.replace("__CARDS255__", json.dumps(cards, separators=(",", ":"))))
    return s


def build(out, src=None):
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=True)
    base = Path(src) if src else W / "agent_original/public/bk31.js"
    code = js(base.read_text())
    subprocess.run(["node", "--check", "-"], input=code, text=True, check=True)
    (dest / "bk31.js").write_text(code)
