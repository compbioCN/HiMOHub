"""Keep GSE134809, its two sensitivity fits, and the paired GSE266616 fit distinct."""

import csv, gzip, io, json
from pathlib import Path
from urllib.parse import parse_qsl
from workflows356 import replace
import regional374 as study

D = Path(__file__).resolve().parent
MODELS = ("atlas", "geo", "v2")


def summary(gene):
    rows = study.compare(gene)
    if not rows["atlas"]["symbol"]:
        raise LookupError
    return dict(
        gene=rows["gene"],
        rows={k: rows[k] for k in (*MODELS, "s362")},
        pairs={k: study.pairs(gene, k) for k in MODELS},
    )


def output(r):
    f = io.StringIO()
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    keys = "project key site case ref gene status reason donors profiles genes pairs_higher pairs_lower effect lo hi p q method adjustment scale correction source_url url".split()
    writer.writerow(["fit", *keys])
    for k, v in r["rows"].items():
        writer.writerow([k, *[v.get(c) for c in keys]])
    return f.getvalue().encode()


def endpoint(h, u, quality):
    try:
        params = parse_qsl(u.query, keep_blank_values=True, max_num_fields=1, strict_parsing=True)
        name = u.path[len("/api/paired376/") :]
        if u.fragment:
            raise ValueError
        with h.server.throttle:
            if name in ("gene.json", "gene.tsv") and params and params[0][0] == "gene":
                d = summary(params[0][1])
                if name.endswith(".json"):
                    return h.js(d)
                raw = output(d)
                filename = "ileal_regions_" + d["gene"] + ".tsv"
            elif not params and name == "audit.tsv":
                raw = study.audit_tsv()
                filename = "GSE134809_library_audit.tsv"
            elif (
                params
                and params[0][0] == "fit"
                and params[0][1] in MODELS
                and name in ("tests.tsv", "counts.tsv", "missing.tsv")
            ):
                fit = params[0][1]
                filename = "GSE134809_" + fit + "_" + name
                data = study._read(name[:-4] + "_" + fit + "374.tsv.gz")
                raw = None
            else:
                raise ValueError
    except ValueError:
        return h.send(400, "Select one gene or a named fit.")
    except LookupError:
        return h.send(404, "No indexed symbol.")
    zipped, plain = quality(h.headers)
    if not (zipped or plain):
        return h.send(406, "No accepted encoding.")
    if raw is None:
        body = data if zipped else gzip.decompress(data)
    else:
        body = gzip.compress(raw, compresslevel=3, mtime=0) if zipped else raw
    h.send_response(200)
    h.attach(filename, "text/tab-separated-values; charset=utf-8")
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
    at = "   if p.startswith('/api/omit371/'):"
    return once(
        src,
        at,
        "   if p.startswith('/api/paired376/'):\n    import tissue376\n    return tissue376.endpoint(self,u,quality252)\n"
        + at,
    )


def build(out):
    src = (D.parents[1] / "HiMOHub_step373/public/study44.js").read_text()
    ui = replace(
        (D / "view.js").read_text(), "__STYLE376__", json.dumps((D / "style.css").read_text())
    )
    at = "async function compareStudy44(root,id,f,tab){"
    src = replace(src, at, ui + "\n" + at)
    at = " if(!menus.length){\n  root.innerHTML='<p>This study has one documented group."
    src = replace(
        src,
        at,
        " if(!abundance&&String(id)==='44'&&start376){root.replaceChildren();resection376(root,true,menus.length>0);return}\n"
        + at,
    )
    at = "  root.innerHTML='<p>This study has one documented group."
    src = replace(
        src,
        at,
        "  if(!abundance&&String(id)==='44'){root.replaceChildren();resection376(root,true);return}\n"
        + at,
    )
    at = " const hint=form.querySelector('.comparisonHint44')"
    src = replace(src, at, " if(!abundance&&String(id)==='44')resection376(root,false)\n" + at)
    at = ' wrap.append(style)\n style.textContent+="#regional362 .joint364'
    src = replace(
        src,
        at,
        """ const compare376=document.createElement('a')
 compare376.textContent='Ileal resection · 10 donor pairs ↗'
 wrap.querySelector('.downloads362').prepend(compare376)
"""
        + at,
    )
    at = "   chosen=gene"
    src = replace(src, at, at + "\n   compare376.href=link376(gene||'S100A8')")
    (out / "study44.js").write_text(src)
