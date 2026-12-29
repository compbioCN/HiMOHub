"""Immutable, concordant rows only. Original model columns and their decimal strings are lossless."""

from pathlib import Path
from functools import lru_cache
from urllib.parse import parse_qsl
import csv, gzip, json
from hashlib import sha256
from agreement348 import PAIRS, download, query
from serve347 import stamp

D = Path(__file__).resolve().parent
PATH = "/api/concordant355.json"


def pack(disease, cell):
    src = download(disease, cell)
    with src.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        keys = reader.fieldnames
        rows = [row for row in reader if row["concordant"] == "1"]
    # A single population is fixed. Keep any varying fields without reconstructing names or URLs.
    constant = {k: rows[0][k] for k in keys if len({r[k] for r in rows}) == 1}
    varying = [k for k in keys if k not in constant]
    counts = query(disease, cell, "same", limit=1)
    assert counts["matches"] == len(rows)
    assert all(r["status_1"] == r["status_2"] == "tested" for r in rows)
    out = dict(
        format=1,
        disease=disease,
        cell=cell,
        keys=keys,
        fixed=constant,
        fields=varying,
        rows=[[r[k] for k in varying] for r in rows],
        common=counts["common"],
    )
    blob = json.dumps(out, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()
    table = D / (src.name + ".json.gz")
    table.write_bytes(gzip.compress(blob, compresslevel=6, mtime=0))
    return dict(
        len_raw=len(blob),
        len_gzip=table.stat().st_size,
        rows=len(rows),
        source=sha256(src.read_bytes()).hexdigest(),
        digest=sha256(table.read_bytes()).hexdigest(),
    )


@lru_cache(maxsize=4)
def packet(src, ss, path, ps):
    item = json.loads((D / "pack.json").read_text())[src.name]
    body = path.read_bytes()
    if (
        sha256(src.read_bytes()).hexdigest() != item["source"]
        or sha256(body).hexdigest() != item["digest"]
    ):
        raise ValueError("Public comparison changed")
    return body


def endpoint(h, u, quality):
    if h.command != "GET":
        return h.send(405, "GET required.")
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=2)
        if u.path != PATH or u.fragment or len(args) != 2 or set(dict(args)) != {"disease", "cell"}:
            raise ValueError
        src = download(**dict(args))
    except ValueError:
        return h.send(400, "Select an available cell population.")
    compressed, plain = quality(h.headers)
    if not compressed and not plain:
        return h.send(406, "No accepted encoding.")
    path = D / (src.name + ".json.gz")
    try:
        if path.is_symlink():
            raise ValueError
        body = packet(src, stamp(src), path, stamp(path))
        if not compressed:
            body = gzip.decompress(body)
    except (OSError, ValueError, KeyError):
        return h.send(503, "Comparison temporarily unavailable.")
    h.send_response(200)
    h.send_header("Content-Type", "application/json;charset=utf-8")
    h.send_header("Cache-Control", "no-store")
    h.send_header("X-Content-Type-Options", "nosniff")
    h.send_header("Content-Length", str(len(body)))
    h.send_header("Vary", "Accept-Encoding")
    if compressed:
        h.send_header("Content-Encoding", "gzip")
    h.end_headers()
    try:
        h.wfile.write(body)
    except (BrokenPipeError, ConnectionResetError, TimeoutError):
        h.close_connection = True


def server_patch(src, once):
    point = "   if p=='/api/agreement348.tsv':"
    return once(
        src,
        point,
        "   if p=='/api/concordant355.json':\n    import fast355\n    return fast355.endpoint(self,u,quality252)\n"
        + point,
    )


def build(out, base):
    s = Path(base).read_text()
    a = s.index("           const resp=await fetch(path,", s.index("function agreementTable348("))
    b = s.index("           content.replaceChildren()", a)
    s = (
        s[:a]
        + """           const {keys,idx,all,common,expand}=await publicRows355(disease,cell)
           if(!box.isConnected)return
"""
        + s[b:]
    )
    tag = " function render(out,q,data,older=false){"
    target = 'Object.fromEntries(keys.map((key,i)=>[key,/^(effect|lo|hi|p|q)_[12]$/.test(key)&&r[i]!==""&&Number.isFinite(+r[i])?+r[i]:r[i]]))'
    assert s.count(target) == s.count(tag) == 1
    (out / "agent65.js").write_text(
        s.replace(target, "expand(r)").replace(tag, (D / "read.js").read_text() + tag)
    )
