from pathlib import Path
from urllib.parse import parse_qsl
from workflows356 import replace
import influence371 as api
import gzip, json

D = Path(__file__).resolve().parent


def endpoint(h, u, quality):
    try:
        with h.server.throttle:
            pairs = parse_qsl(
                u.query, keep_blank_values=True, max_num_fields=2, strict_parsing=True
            )
            a = dict(pairs)
            if len(a) != len(pairs) or u.fragment:
                raise ValueError
            if u.path == "/api/omit371/gene.json" and set(a) == {"gene", "lineage"}:
                return h.js(api.query(**a))
            if u.path == "/api/omit371/proportions.json" and set(a) == {"lineage"}:
                r = next(
                    (
                        r
                        for r in api.composition()
                        if r["lineage"] == a["lineage"] and r["status"] == "observed"
                    ),
                    None,
                )
                if not r:
                    raise ValueError
                return h.js(r)
            if u.path == "/api/omit371/gene.tsv" and set(a) == {"gene"}:
                body = api.gene_tsv(a["gene"])
                name = a["gene"].upper()
            elif u.path == "/api/omit371/proportions.tsv" and not a:
                body = api.composition_tsv()
                name = "proportions"
            else:
                raise ValueError
    except ValueError:
        return h.send(400, "Select one measured gene and cell class.")
    zipped, plain = quality(h.headers)
    if not (zipped or plain):
        return h.send(406, "No accepted encoding.")
    if zipped:
        body = gzip.compress(body, compresslevel=3, mtime=0)
    h.send_response(200)
    h.attach(
        "GSE266616_ileum_" + name + "_omit_one_pair.tsv", "text/tab-separated-values; charset=utf-8"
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
    at = "   if p.startswith('/api/lineages367/'):"
    return once(
        src,
        at,
        "   if p.startswith('/api/omit371/'):\n    import omit371\n    return omit371.endpoint(self,u,quality252)\n"
        + at,
    )


def build(out):
    js = (D.parents[1] / "HiMOHub_step368/public/study44.js").read_text()
    at = "function pieces367(wrap){"
    js = replace(js, at, (D / "view.js").read_text() + "\n" + at)
    js = replace(
        js,
        " function proportions({rows,summary:s}){",
        " const audit371=omit371(box,panel)\n function proportions({rows,summary:s}){",
    )
    js = replace(
        js,
        "    redraw().then(heading)",
        """    audit371(null)
    redraw().then(()=>{
      heading()
      if(!box.open||!wrap.open||!box.isConnected||!panel.querySelector('.wrap367'))return
      if(view==='gene'&&cached?.gene===current)audit371(cached.rows,current)
      else if(view==='composition'&&composition)audit371(composition.rows.filter(x=>x.p!=null),'')
    })""",
    )
    at = " const pieces=pieces367(wrap)"
    js = replace(
        js, at, " style.textContent+=" + json.dumps((D / "style.css").read_text()) + "\n" + at
    )
    js = replace(
        js,
        "wrap.querySelectorAll('.inputs362 button')",
        "wrap.querySelectorAll('.inputs362 button:not(.ask371)')",
    )
    (out / "study44.js").write_text(js)
