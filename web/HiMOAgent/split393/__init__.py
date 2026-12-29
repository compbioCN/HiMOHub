"""Read-only S393 query and downloads. Installs before the S388 GET route."""

from urllib.parse import parse_qsl
import csv, io, gzip, json
from .engine import query, run, SourceError


def rows(d, kind):
    for s in d["studies"]:
        ids = dict(
            release=d["release"],
            x=d["x"],
            y=d["y"],
            study_id=s["id"],
            project=s["project"],
            site=s["site"],
            case_region=s["case"],
            ref_region=s["ref"],
            n_pairs=s["n_pairs"],
            unmeasured=",".join(s["unmeasured"]),
            excluded_pairs=",".join(s["excluded_pairs"]),
            primary_cells=20,
            primary_counts=10000,
            strict_cells=40,
            strict_counts=20000,
            source_url=s["source_url"],
        )
        if kind == "summary":
            yield {**ids, **s["summary"], "s388_total_holm_tests": d["s388_total_holm_tests"]}
            for row in s["lineages"]:
                yield {**ids, **row}
        elif kind == "pairs":
            for row in s["pairs"]:
                yield {**ids, "lineage": "all", "label": s["summary"]["label"], **row}
        elif kind == "details":
            for row in s.get("selected_pairs", s.get("details", [])):
                yield {**ids, **row}
        else:
            raise ValueError


def export(d, kind):
    seq = rows(d, kind)
    first = next(seq, None)
    if not first:
        raise ValueError
    out = io.StringIO()
    wr = csv.DictWriter(out, fieldnames=tuple(first), delimiter="\t", lineterminator="\n")
    wr.writeheader()
    wr.writerow(first)
    wr.writerows(seq)
    return out.getvalue().encode("utf-8")


def summary_tsv(x, y):
    return export(query(x, y), "summary")


def pairs_tsv(x, y):
    return export(query(x, y), "pairs")


def details_tsv(x, y, lineage="all"):
    return export(run(x, y, lineage, full=True), "details")


def payload(u):
    name = u.path[len("/api/split393/") :]
    if u.fragment or len(u.query) > 128:
        raise ValueError
    fields = parse_qsl(
        u.query, errors="strict", strict_parsing=True, keep_blank_values=True, max_num_fields=3
    )
    args = dict(fields)
    if len(fields) != len(args) or set(args) not in ({"x", "y"}, {"x", "y", "lineage"}):
        raise ValueError
    if name not in ("pairs.json", "summary.json", "summary.tsv", "pairs.tsv", "details.tsv"):
        raise ValueError
    if "lineage" in args and name not in ("details.tsv", "pairs.json"):
        raise ValueError
    d = run(**args, full=(name == "details.tsv"))
    if name.endswith(".json"):
        if name == "summary.json":
            for s in d["studies"]:
                del s["pairs"]
        return json.dumps(d, separators=(",", ":"), allow_nan=False).encode("utf-8"), None
    filename = (
        "ileum_split_"
        + d["x"]
        + "_"
        + d["y"]
        + "_"
        + (d["lineage"] + "_" if name == "details.tsv" else "")
        + name
    )
    return export(d, name[:-4]), filename


def endpoint(h, u, quality):
    if h.command != "GET":
        return h.send(405, "Use GET.")
    zipped, plain = quality(h.headers)
    if not (zipped or plain):
        return h.send(406, "No accepted encoding.")
    try:
        with h.server.throttle:
            raw, name = payload(u)
    except LookupError:
        return h.send(404, "No indexed symbol.")
    except ValueError:
        return h.send(400, "Select two distinct indexed symbols.")
    except (SourceError, OSError, EOFError):
        return h.send(503, "Paired study data unavailable.")
    data = gzip.compress(raw, compresslevel=2, mtime=0) if zipped else raw
    h.send_response(200)
    if name:
        h.attach(name, "text/tab-separated-values; charset=utf-8")
    else:
        h.send_header("Content-Type", "application/json; charset=utf-8")
        h.send_header("Cache-Control", "no-store")
        h.send_header("X-Content-Type-Options", "nosniff")
    h.send_header("Content-Length", str(len(data)))
    h.send_header("Vary", "Accept-Encoding")
    if zipped:
        h.send_header("Content-Encoding", "gzip")
    h.end_headers()
    try:
        h.wfile.write(data)
    except (BrokenPipeError, ConnectionResetError, TimeoutError):
        h.close_connection = True


def server_patch(src, once):
    at = "   if p.startswith('/api/codetect388/'):"
    return once(
        src,
        at,
        "   if p.startswith('/api/split393/'):\n    import split393\n    return split393.endpoint(self,u,quality252)\n"
        + at,
    )
