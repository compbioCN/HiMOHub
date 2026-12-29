"""Supplementary donor audit on the audited array groupings only."""

from pathlib import Path
from urllib.parse import parse_qsl
from workflows356 import replace
import partial384 as audit
import json

D = Path(__file__).resolve().parent


def endpoint(h, u, svc):
    try:
        args = parse_qsl(u.query, strict_parsing=True, max_num_fields=5, keep_blank_values=True)
        d = dict(args)
        ext = u.path.removeprefix("/api/partial384/trace.")
        if (
            len(args) != len(d)
            or set(d) - {"idx", "key", "field", "gene", "gene2"}
            or ext not in ("tsv", "json")
        ):
            raise ValueError
        for k in ["gene", "gene2"]:
            if any(not v.isprintable() for v in d.get(k, "")) or d.get(k, "").lstrip().startswith(
                ("=", "+", "@", "-")
            ):
                raise ValueError
        if not audit.supports(d.get("key"), d.get("field")):
            raise ValueError
        with h.server.throttle:
            if ext == "json":
                return h.js(audit.query(svc, d))
            return h.stream(
                "HiMOHub_" + d.get("idx", "") + "_donors.tsv",
                "text/tab-separated-values; charset=utf-8",
                [audit.tsv(svc, d)],
            )
    except (ValueError, KeyError, LookupError):
        return h.send(400, "Choose a verified matrix, grouping and measured feature.")


def server_patch(src, once):
    at = "   if p.startswith('/api/ileal382/'):"
    return once(
        src,
        at,
        "   if p.startswith('/api/partial384/'):\n    import donorview384\n    return donorview384.endpoint(self,u,cached46.svc)\n"
        + at,
    )


def build(out):
    old = (D.parents[1] / "HiMOHub_step381/public/bk31.js").read_text()
    sets = json.loads(audit._read("catalog384.json"))["matrices"]
    index = {k: list(r["fields"]) for k, r in sets.items()}
    mod = replace(
        (D / "fold.js").read_text(), "__GROUPS384__", json.dumps(index, separators=(",", ":"))
    )
    old = replace(
        old,
        "   async function draw(){\n    const ticket=++seq",
        mod + "\n   async function draw(){\n    const ticket=++seq",
    )
    tag = "     if(!score)example281($('draw'),params,z)"
    (out / "bk31.js").write_text(replace(old, tag, "\n     if(!score)audit384(params)\n" + tag))
