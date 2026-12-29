"""Offer only source-verified within-subject contrasts on single-gene pages."""

from pathlib import Path
from urllib.parse import parse_qsl
import json
from workflows356 import replace
import pairarray392 as paired

D = Path(__file__).resolve().parent
API = "/api/pairarray392/"


def endpoint(h, u, quality):
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=4)
        d = dict(args)
        name = u.path[len(API) :]
        if (
            len(args) != len(d)
            or u.fragment
            or name not in ("options.json", "pair.json", "pairs.tsv", "genes.tsv")
        ):
            raise ValueError
        fields = {"idx", "key"}
        if name != "options.json":
            fields.add("code")
        if name in ("pair.json", "pairs.tsv"):
            fields.add("gene")
        if (
            d.keys() != fields
            or not paired.supports(d["key"], d["idx"])
            or not all(x.strip() and x.isprintable() and len(x) <= 96 for x in d.values())
        ):
            raise ValueError
        with h.server.throttle:
            if name == "options.json":
                return h.js(paired.options(d))
            if name == "pair.json":
                return h.js(paired.query(d))
            zip_ok, plain = quality(h.headers)
            if not (zip_ok or plain):
                return h.send(406, "Select a supported encoding.")
            title, mime, parts = paired.download(d, name.split(".")[0])
            if zip_ok:
                from transport370 import compress

                parts = compress(parts)
            return h.stream(title, mime, parts, encoding370="gzip" if zip_ok else "identity")
    except (ValueError, KeyError, LookupError):
        return h.send(400, "Choose a verified matrix, contrast and gene.")


def server_patch(src, once):
    at = "   if p.startswith('/api/partial384/'):"
    return once(
        src,
        at,
        "   if p.startswith('/api/pairarray392/'):\n    import pairview392\n    return pairview392.endpoint(self,u,quality252)\n"
        + at,
    )


def build(out):
    original = (D.parents[1] / "HiMOHub_step390/public/bk31.js").read_text()
    keys = {m["key"]: len(m["comparisons"]) for m in paired.options()}
    extra = replace((D / "fold.js").read_text(), "__PAIRS392__", json.dumps(keys))
    marker = "   function audit384(params){"
    original = replace(original, marker, extra + "\n" + marker)
    tag = "     if(!score)audit384(params)"
    (out / "bk31.js").write_text(
        replace(original, tag, tag + "\n     if(!score&&!pair)paired392(params,z.labels[0])")
    )
