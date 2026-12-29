"""Initial-baseline comparison for the selected time pair."""

from pathlib import Path
from urllib.parse import parse_qsl
import retention401 as audit
from workflows356 import replace

D = Path(__file__).resolve().parent
PREFIX = "/api/retention401/"


def endpoint(h, u, quality, audit=audit, prefix=PREFIX):
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=4)
        d = dict(args)
        name = u.path[len(prefix) :]
        genes = {"key", "idx", "code"}
        if name in {"pairs.tsv", "pair.json"}:
            genes.add("gene")
        if (
            d.keys() != genes
            or len(d) != len(args)
            or u.fragment
            or not all(x.strip() and x.isprintable() and len(x) <= 96 for x in d.values())
        ):
            raise ValueError
        if not audit.supports(d["key"], d["idx"]):
            raise ValueError
        with h.server.throttle:
            if name == "pair.json":
                return h.js(audit.query(d))
            if name not in ("genes.tsv", "pairs.tsv", "overlap.tsv"):
                raise ValueError
            zipped, plain = quality(h.headers)
            if not (zipped or plain):
                return h.send(406, "Select a supported encoding.")
            title, mime, parts = audit.download(d, name.split(".")[0])
            if zipped:
                from transport370 import compress

                parts = compress(parts)
            return h.stream(title, mime, parts, encoding370="gzip" if zipped else "identity")
    except (ValueError, KeyError, LookupError):
        return h.send(400, "Choose a study, visit pair and gene.")


def server_patch(src, once):
    at = "   if p.startswith('/api/fixed399/'):"
    return once(
        src,
        at,
        "   if p.startswith('/api/retention401/'):\n    import visit401\n    return visit401.endpoint(self,u,quality252)\n"
        + at,
    )


def build(out):
    src = (D.parents[1] / "HiMOHub_step399/public/bk31.js").read_text()
    tag = "           const peers=add(area,'details')"
    src = replace(src, tag, (D / "baseline.js").read_text() + "\n" + tag)
    (out / "bk31.js").write_text(src)
