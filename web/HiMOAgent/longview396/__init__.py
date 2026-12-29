"""Add the three independently verified longitudinal series to S392's public comparisons."""

import json
from pathlib import Path
from urllib.parse import parse_qsl
from workflows356 import replace
import long396
import pairview392

D = Path(__file__).resolve().parent


def endpoint(h, u, quality):
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=4)
        d = dict(args)
        if not long396.supports(d.get("key")):
            return pairview392.endpoint(h, u, quality)
        if (
            len(d) != len(args)
            or u.fragment
            or not all(x.strip() and x.isprintable() and len(x) <= 96 for x in d.values())
        ):
            raise ValueError
        name = u.path[len(pairview392.API) :]
        fields = {"idx", "key"}
        if name != "options.json":
            fields.add("code")
        if name != "options.json" and name != "genes.tsv":
            fields.add("gene")
        if d.keys() != fields or not long396.supports(d["key"], d["idx"]):
            raise ValueError
        with h.server.throttle:
            if name == "options.json":
                return h.js(long396.options(d))
            if name == "pair.json":
                return h.js(long396.query(d))
            if name not in ("genes.tsv", "pairs.tsv"):
                raise ValueError
            zipped, plain = quality(h.headers)
            if not (zipped or plain):
                return h.send(406, "Unsupported encoding.")
            title, mime, parts = long396.download(d, name.split(".")[0])
            if zipped:
                from transport370 import compress

                parts = compress(parts)
            return h.stream(title, mime, parts, encoding370="gzip" if zipped else "identity")
    except (ValueError, KeyError, LookupError):
        return h.send(400, "Choose a study, visit pair and gene.")


def server_patch(src, once):
    return once(
        src,
        "    import pairview392\n    return pairview392.endpoint(self,u,quality252)",
        "    import longview396\n    return longview396.endpoint(self,u,quality252)",
    )


def build(out):
    src = (D.parents[1] / "agent_pairarray/public/bk31.js").read_text()
    index = lambda m: {r["key"]: len(r["comparisons"]) for r in m.options()}
    older = index(pairview392.paired)
    new = index(long396)
    assert not older.keys() & new.keys()
    src = replace(src, json.dumps(older), json.dumps({**older, **new}))
    tag = "       add(report,'div',z.population+' · '+z.n+'/'+z.paired+' complete pairs')"
    src = replace(
        src,
        tag,
        """       if(z.arm){
         const counts=add(report,'div',z.population+' · '+z.n+' complete pairs')
         counts.dataset.long396=''
         add(report,'div',z.first_label+' (n = '+z.n_first+') · '+z.second_label+' (n = '+z.n_second+')')
       }else add(report,'div',z.population+' · '+z.n+'/'+z.paired+' complete pairs')""",
    )
    tag = "       add(trace,'div',z.donors+' donor codes"
    src = replace(
        src,
        tag,
        """       if(z.arm){
          add(trace,'div',z.donors+' participants in this arm · '+z.only_first+' later visit only · '+z.only_second+' earlier visit only · '+z.neither+' neither visit')
          add(trace,'div',z.project+' · '+z.unique_paired_donors+' of '+z.case_donors+' patients in at least one study comparison')
       }else add(trace,'div',z.donors+' donor codes""",
    )
    (out / "bk31.js").write_text(src)
