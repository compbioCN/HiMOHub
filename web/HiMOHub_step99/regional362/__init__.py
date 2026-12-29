"""GSE266616. Keep the two different contrasts, fits and BH families separate."""

from pathlib import Path
from urllib.parse import parse_qsl
import gzip
import ileum362 as data
import expand357

D = Path(__file__).resolve().parent
FILES = {"tests": "tests362.tsv.gz", "missing": "missing362.tsv.gz", "coverage": "pairing362.tsv"}


def compare(gene):
    r = data.query(gene)
    main = expand357.query(r["gene"], "CD", "Ileum")["rows"]
    if len(main) != 1 or main[0]["project"] != r["project"]:
        raise ValueError("Scope changed")
    return dict(paired=r, overall=main[0], points=data.pairs(gene))


def endpoint(h, u, quality):
    try:
        if u.fragment:
            raise ValueError
        args = parse_qsl(u.query, max_num_fields=1, keep_blank_values=True, strict_parsing=True)
        with h.server.throttle:
            if u.path == "/api/ileum362.json":
                if len(args) != 1 or args[0][0] != "gene":
                    raise ValueError
                item = compare(args[0][1])
                return h.js(item)
            name = u.path.rsplit("/", 1)[-1].split(".")[0]
            if name not in FILES or u.path != "/api/ileum362/" + name + ".tsv" or args:
                raise ValueError
            zipped, plain = quality(h.headers)
            if not zipped and not plain:
                return h.send(406, "No accepted encoding.")
            src = FILES[name]
            body = data._read(src)
            if src.endswith(".gz") and not zipped:
                body = gzip.decompress(body)
            elif not src.endswith(".gz") and zipped:
                body = gzip.compress(body, mtime=0)
    except ValueError:
        return h.send(400, "Select a single gene or the full paired table.")
    h.send_response(200)
    h.attach(
        "GSE266616_inflamed_minus_adjacent_" + name + ".tsv",
        "text/tab-separated-values; charset=utf-8",
    )
    h.send_header("Vary", "Accept-Encoding")
    h.send_header("Content-Length", str(len(body)))
    if zipped:
        h.send_header("Content-Encoding", "gzip")
    h.end_headers()
    try:
        h.wfile.write(body)
    except (BrokenPipeError, ConnectionResetError, TimeoutError):
        h.close_connection = True


def server_patch(src, once):
    at = "   if p=='/api/opposing356.json':"
    return once(
        src,
        at,
        "   if p=='/api/ileum362.json' or p.startswith('/api/ileum362/'):\n    import regional362\n    return regional362.endpoint(self,u,quality252)\n"
        + at,
    )


def build(out):
    import json
    from workflows356 import replace

    s = (D.parents[1] / "HiMOHub_step357/public/study44.js").read_text()
    at = "const Exact225=(()=>{"
    code = replace(
        (D / "view.js").read_text(), "__STYLE362__", json.dumps((D / "style.css").read_text())
    )
    s = replace(s, at, code + "\n" + at)
    at = "  const exported=table.exportRows222"
    s = replace(
        s,
        at,
        "  const regional=String(id)==='51'&&model==='new51_ileum__Total'&&!flip?regional362(block,term):null\n"
        + at,
    )
    at = "   save(symbol,filter)"
    s = replace(s, at, at + "\n   regional?.(symbol)")
    at = "filter225:null,from70:Donor70.origin70()}))"
    s = replace(
        s,
        at,
        at[:-1]
        + "+(!abundance&&!flip&&population==='new51_ileum__Total'&&location.hash==='#regional362'?location.hash:''))",
    )
    (out / "study44.js").write_text(s)
