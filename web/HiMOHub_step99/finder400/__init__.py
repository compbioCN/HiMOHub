"""A bounded single-symbol lookup across verified within-person contrasts."""

import csv, io, re, hashlib, json
from functools import lru_cache
from pathlib import Path
from urllib.parse import parse_qsl, urlencode
import numpy as np
from .digest import SHA
import arrayalias387 as terms
from workflows356 import replace

D = Path(__file__).resolve().parent
PREFIX = "/api/finder400/"


def validate():
    for name, expected in zip(("meta.json", "values.bin"), SHA):
        with (D / name).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != expected:
                raise OSError("Rebuild paired index")


@lru_cache(maxsize=1)
def matrices():
    validate()
    rows = json.loads((D / "meta.json").read_bytes())
    for m in rows:
        names = m.pop("names")
        m["genes"] = {k.upper(): (k, i) for i, k in enumerate(names)}
        m["data"] = np.memmap(
            D / "values.bin",
            dtype="<f8",
            mode="r",
            offset=m["offset"],
            shape=(len(names), len(m["plans"]), 6),
        )
    return rows


def query(gene):
    if not isinstance(gene, str) or not gene.isprintable() or len(gene) > 64:
        raise ValueError
    key = " ".join(terms.normalized(gene).split())
    if key in terms.GROUPS:
        return dict(
            alias=key,
            choices=[
                terms.DISPLAY.get(g, g)
                for g in terms.GROUPS[key]
                if any(g in m["genes"] for m in matrices())
            ],
        )
    val = terms.ALIAS.get(key, key)
    if not re.fullmatch("[A-Z0-9][A-Z0-9._-]{0,63}", val):
        raise ValueError
    considered = 0
    results = []
    symbol = None
    for m in matrices():
        project = {k: m[k] for k in ("project", "scope", "key", "idx", "platform", "source_url")}
        project["n_plans"] = len(m["plans"])
        row = m["genes"].get(val)
        items = []
        if row:
            label, i = row
            symbol = symbol or label
            for plan, stats in zip(m["plans"], m["data"][i]):
                test = dict(plan)
                test.update(zip(("effect", "lo", "hi", "p", "q"), map(float, stats)))
                url = (
                    "/assay?"
                    + urlencode(dict(idx=m["idx"], key=m["key"], mode="expression", gene=label))
                    + "#paired392?code="
                    + test["code"]
                )
                test.update(n=int(stats[5]), url=url, gene=label)
                items.append(test)
            considered += len(items)
        results.append(dict(**project, plans=items))
    if not considered:
        raise LookupError
    return dict(
        gene=symbol,
        assayed=sum(bool(m["plans"]) for m in results),
        contrasts=considered,
        studies=results,
    )


def export(d):
    out = io.StringIO()
    fields = "gene project scope platform key idx code first_label second_label population kind n paired effect lo hi p q tested method scale original source_url url".split()
    writer = csv.DictWriter(out, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for m in d["studies"]:
        for item in m["plans"]:
            row = {**m, **item}
            writer.writerow(
                {
                    k: ("'" + v if isinstance(v, str) and v.startswith(("=", "+", "-", "@")) else v)
                    for k, v in row.items()
                    if k in fields
                }
            )
    return out.getvalue().encode()


def endpoint(h, u, quality):
    try:
        if h.command != "GET":
            return h.send(405, "Use GET.")
        if len(u.query) > 260 or u.fragment:
            raise ValueError
        name = u.path[len(PREFIX) :]
        if name not in ("results.json", "results.tsv"):
            raise ValueError
        pairs = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=1)
        if not pairs or pairs[0][0] != "gene":
            raise ValueError
        with h.server.throttle:
            d = query(pairs[0][1])
            if name.endswith(".json"):
                return h.js(d)
            if not d.get("gene"):
                raise ValueError
            zipped, plain = quality(h.headers)
            if not (zipped or plain):
                return h.send(406, "Unsupported encoding.")
            chunks = [export(d)]
            if zipped:
                from transport370 import compress

                chunks = compress(chunks)
            return h.stream(
                "HiMOHub_visit_pairs.tsv",
                "text/tab-separated-values; charset=utf-8",
                chunks,
                encoding370="gzip" if zipped else "identity",
            )
    except LookupError:
        return h.send(404, "No measurements in these series.")
    except ValueError:
        return h.send(400, "Enter one gene symbol.")
    except OSError:
        return h.send(503, "Study index unavailable.")


def server_patch(src, once):
    tag = "   if p.startswith('/api/fixed399/'):"
    return once(
        src,
        tag,
        "   if p.startswith('/api/finder400/'):\n    import finder400\n    return finder400.endpoint(self,u,quality252)\n"
        + tag,
    )


def build(out):
    src = (D.parents[1] / "HiMOHub_step243/public/mx31.js").read_text()
    tag = "async function catalog(){"
    src = replace(
        src,
        tag,
        (D / "finder.js").read_text()
        + "\n"
        + tag
        + "\n if(par.get('tool')==='paired')return finder400()",
    )
    tag = "+b30('/analysis?tool=models','Find RNA references','references243')"
    src = replace(
        src, tag, tag + "+b30('/analysis?tool=paired','Within-donor microarrays','paired400')"
    )
    (out / "mx31.js").write_text(src)
