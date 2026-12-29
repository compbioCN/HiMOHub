from pathlib import Path
from urllib.parse import parse_qsl
import gzip, json
from workflows356 import replace
import lineages367 as data

D = Path(__file__).resolve().parent


def endpoint(h, u, quality):
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=1)
        if u.fragment:
            raise ValueError
        with h.server.throttle:
            if u.path == "/api/lineages367/composition.json" and not args:
                meta = data.summary()
                keys = "global_p global_count permutations observed_lineages unobserved_lineages holm05 min_profiles min_counts common_genes".split()
                return h.js(dict(rows=data.composition(), summary={k: meta[k] for k in keys}))
            if (
                u.path in ("/api/lineages367/gene.json", "/api/lineages367/gene.tsv")
                and len(args) == 1
                and args[0][0] == "gene"
            ):
                record = data.query(args[0][1])
                if u.path.endswith("json"):
                    return h.js(record)
                if not record["rows"]:
                    return h.send(404, "No components for this gene.")
                name = record["gene"] + "_components"
                raw = data.gene_tsv(record["gene"])
            elif not args and u.path == "/api/lineages367/composition.tsv":
                name = "composition"
                raw = data.composition_tsv()
            elif not args and u.path == "/api/lineages367/donors.tsv":
                name = "composition_by_pair"
                raw = data.donors_tsv()
            else:
                raise ValueError
    except ValueError:
        return h.send(400, "Select one registered table or gene.")
    zipped, plain = quality(h.headers)
    if not zipped and not plain:
        return h.send(406, "No accepted encoding.")
    body = gzip.compress(raw, compresslevel=3, mtime=0) if zipped else raw
    h.send_response(200)
    h.attach("GSE266616_ileum_" + name + ".tsv", "text/tab-separated-values; charset=utf-8")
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
    at = "   if p=='/api/ileum364.tsv':"
    return once(
        src,
        at,
        "   if p.startswith('/api/lineages367/'):\n    import pieces367\n    return pieces367.endpoint(self,u,quality252)\n"
        + at,
    )


def build(out):
    s = (D.parents[1] / "HiMOHub_step364/public/study44.js").read_text()
    at = "function regional362(block,term){"
    s = replace(s, at, (D / "view.js").read_text() + "\n" + at)
    s = replace(
        s,
        "\n joint364(wrap,pick)",
        "\n style.textContent+="
        + json.dumps((D / "style.css").read_text())
        + "\n const pieces=pieces367(wrap)\n joint364(wrap,pick)",
    )
    s = replace(
        s,
        "   chosen=gene\n   search.value=gene",
        "   chosen=gene\n   pieces(gene)\n   search.value=gene",
    )
    (out / "study44.js").write_text(s)
