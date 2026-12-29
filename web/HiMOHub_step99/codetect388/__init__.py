"""S388 read-only paired ileum co-detection API. No browser state or upload."""

from urllib.parse import parse_qsl
import csv, gzip, io, json
from .engine import catalog, query, family, SourceError


def header(d, r):
    return dict(
        release=d["release"],
        x=d["x"],
        y=d["y"],
        study_id=r["id"],
        project=r["project"],
        site=r["site"],
        case_region=r["case"],
        ref_region=r["ref"],
        lineage=r["lineage"],
        label=r["label"],
        unmeasured=",".join(r["unmeasured"]),
        excluded_pairs=",".join(r["excluded_pairs"]),
        panel_size=r["panel_size"],
        holm_tests=d["holm_tests"],
        source_url=r["source_url"],
    )


def flatten(base, a, b):
    return {
        **base,
        **{"case_" + k: v for k, v in a.items()},
        **{"ref_" + k: v for k, v in b.items()},
    }


def records(d, summary):
    for study in d["studies"]:
        h = header(d, study)
        if summary:
            yield flatten({**h, **study["summary"]}, study["case_total"], study["ref_total"])
            continue
        for r in study["pairs"]:
            row = {**h, **{k: v for k, v in r.items() if k not in ("case", "ref")}}
            yield flatten(row, r["case"], r["ref"])


def export(d, summary=False):
    it = records(d, summary)
    first = next(it)
    out = io.StringIO()
    wr = csv.DictWriter(out, fieldnames=tuple(first), delimiter="\t", lineterminator="\n")
    wr.writeheader()
    wr.writerow(first)
    wr.writerows(it)
    return out.getvalue().encode("utf-8")


def pairs_tsv(x, y, lineage="all"):
    return export(query(x, y, lineage))


def summary_tsv(x, y):
    return export(family(x, y), True)


def response(u):
    name = u.path[len("/api/codetect388/") :]
    if u.fragment or len(u.query) > 128:
        raise ValueError
    args = parse_qsl(
        u.query, strict_parsing=True, keep_blank_values=True, max_num_fields=3, errors="strict"
    )
    p = dict(args)
    if len(p) != len(args):
        raise ValueError
    if name == "catalog.json" and not p:
        d = catalog()
    elif name in ("pairs.json", "pairs.tsv") and set(p) in ({"x", "y"}, {"x", "y", "lineage"}):
        d = query(**p)
        if name == "pairs.tsv":
            return export(d), "ileum_" + d["x"] + "_" + d["y"] + "_" + d["lineage"] + ".tsv"
    elif name == "summary.tsv" and set(p) == {"x", "y"}:
        d = family(**p)
        return export(d, True), "ileum_" + d["x"] + "_" + d["y"] + "_all_populations.tsv"
    else:
        raise ValueError
    return json.dumps(d, separators=(",", ":"), allow_nan=False).encode("utf-8"), None


def endpoint(h, u, quality):
    if h.command != "GET":
        return h.send(405, "Use GET.")
    zipped, plain = quality(h.headers)
    if not (zipped or plain):
        return h.send(406, "No accepted encoding.")
    try:
        with h.server.throttle:
            raw, filename = response(u)
    except LookupError:
        return h.send(404, "No indexed symbol.")
    except ValueError:
        return h.send(400, "Select two distinct indexed symbols and an optional lineage.")
    except (SourceError, OSError, EOFError):
        return h.send(503, "Study index unavailable.")
    body = gzip.compress(raw, compresslevel=2, mtime=0) if zipped else raw
    h.send_response(200)
    if filename:
        h.attach(filename, "text/tab-separated-values; charset=utf-8")
    else:
        h.send_header("Content-Type", "application/json; charset=utf-8")
        h.send_header("Cache-Control", "no-store")
        h.send_header("X-Content-Type-Options", "nosniff")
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
    at = "   if p.startswith('/api/paired376/'):"
    return once(
        src,
        at,
        "   if p.startswith('/api/codetect388/'):\n    import codetect388\n    return codetect388.endpoint(self,u,quality252)\n"
        + at,
    )
