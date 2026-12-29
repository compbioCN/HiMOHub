"""Scheduled observations, with no interpolation across unmeasured visits."""

from pathlib import Path
from functools import lru_cache
from urllib.parse import parse_qsl
from collections import defaultdict
import json
import numpy as np
import long396 as src
import fixed399 as fixed
import retention401 as baseline
from ._checksum import SHA, SOURCE, FIXED, BASE

D = Path(__file__).resolve().parent
PREFIX = "/api/serial407/"
SCOPE = ("all", "paired", "complete")
SEQS = {
    "": ("arm", ""),
    ".": ("unassigned", "Unassigned"),
    "Discontinued": ("stopped", "Discontinued"),
    "Pbo": ("pbo", "Placebo"),
    "Ust8W": ("ust8w", "Ust8W"),
    "Ust12W": ("ust12w", "Ust12W"),
}
ARM = {
    "Pbo": "Placebo",
    "Ust": "Ustekinumab",
    "IFN-K": "IFN-K",
    "PBO": "Placebo",
    "Canakinumab": "Canakinumab",
    "Placebo": "Placebo",
}
FIELDS = (
    "project",
    "idx",
    "key",
    "code",
    "gene",
    "tissue",
    "arm",
    "maintenance",
    "sequence",
    "scope",
    "outside_schedule",
    "scale",
    "first_label",
    "second_label",
    "donor",
    "paired",
    "complete",
    "visit",
    "visit_code",
    "sample",
    "measured",
    "value",
    "n_measured",
    "n_missing",
    "q1",
    "median",
    "q3",
    "source_url",
    "source_sha256",
)


@lru_cache(maxsize=1)
def _catalog():
    if (src.SHA, fixed.SHA, baseline.SHA) != (SOURCE, FIXED, BASE):
        raise ValueError("Refresh the longitudinal expression audit.")
    path = D / "catalog.json"
    src._audit(path, SHA)
    return json.loads(path.read_bytes())


def supports(key, idx=None):
    return src.supports(key, idx) and key in _catalog()


def _stats(rows, scope):
    group = [q for q in rows if scope == "all" or q[scope]]
    if not group:
        return dict(n=0, distribution=[])
    stats = []
    for values in zip(*(q["values"] for q in group), strict=True):
        a = [v for v in values if v is not None]
        quartiles = (
            list(map(float, np.quantile(a, [0.25, 0.5, 0.75], method="linear")))
            if a
            else [None] * 3
        )
        stats.append(
            dict(
                n_measured=len(a),
                n_missing=len(values) - len(a),
                q1=quartiles[0],
                median=quartiles[1],
                q3=quartiles[2],
            )
        )
    return dict(n=len(group), distribution=stats)


def query(d):
    md, r = src._pick(d)
    k = md["key"]
    series = _catalog()[k]
    plan = series["plans"][r["code"]]
    names, index, x = src._matrix(k)
    i = src._lookup(k, d.get("gene"), index)
    out = dict(
        **src._meta(md),
        gene=None,
        row=None,
        status="not_measured",
        code=r["code"],
        first_label=r["first"],
        second_label=r["second"],
        arm=r["arm"],
        n=r["donors"],
        paired=r["paired"],
        first=plan["first"],
        second=plan["second"],
        complete=fixed._catalog()[k]["plans"][r["code"]]["fixed_n"],
        sequences=[],
        visits=list(series["visits"]),
        visit_codes=list(series["visit_codes"]),
        short=list(series["short"]),
    )
    if i is None:
        return out
    out.update(gene=names[i], row=i + 1, status="measured")
    seq = defaultdict(list)
    for subject in series["subjects"]:
        if (
            subject["arm"] != r["arm"]
            or r["maintenance"]
            and r["maintenance"] != subject["maintenance"]
        ):
            continue
        cols = subject["columns"]
        values = [src._num(x[i, j]) if j is not None else None for j in cols]
        if any(v is None and j is not None for v, j in zip(values, cols)):
            raise ValueError("Verify expression completeness.")
        paired = values[plan["first"]] is not None and values[plan["second"]] is not None
        seq[subject["maintenance"]].append(
            dict(
                donor="D%03d" % subject["ident"],
                values=values,
                samples=[md["samples"][j] if j is not None else None for j in cols],
                paired=paired,
                complete=None not in cols,
                outside_schedule=subject["outside"],
            )
        )
    for m, rows in seq.items():
        symbol, label = SEQS[m]
        name = ARM[r["arm"]] + (" → " + label if m else "")
        out["sequences"].append(
            dict(
                id=symbol,
                label=name,
                maintenance=m,
                rows=rows,
                cohorts={scope: _stats(rows, scope) for scope in SCOPE},
            )
        )
    out["sequences"].sort(key=lambda s: (-s["cohorts"]["paired"]["n"], -len(s["rows"]), s["id"]))
    for scope, target in zip(SCOPE, ("n", "paired", "complete")):
        if sum(s["cohorts"][scope]["n"] for s in out["sequences"]) != out[target]:
            raise ValueError("Verify the visit counts.")
    return out


def _stream(z, seq, scope):
    yield src._line(FIELDS)
    head = {**z, "sequence": seq["label"], "maintenance": seq["maintenance"], "scope": scope}
    for row in seq["rows"]:
        if scope != "all" and not row[scope]:
            continue
        for i, v in enumerate(row["values"]):
            state = dict(
                **{k: row[k] for k in ("donor", "paired", "complete", "outside_schedule")},
                visit=z["visits"][i],
                visit_code=z["visit_codes"][i],
                sample=row["samples"][i],
                measured=v is not None,
                value=v,
                **seq["cohorts"][scope]["distribution"][i],
            )
            obj = {**head, **state}
            yield src._line(obj[k] for k in FIELDS)


def download(d):
    z = query(d)
    scope = d.get("scope")
    seq = next((item for item in z["sequences"] if item["id"] == d.get("sequence")), None)
    if not seq or scope not in SCOPE or not seq["cohorts"][scope]["n"]:
        raise ValueError("Choose a measured gene, sequence and cohort.")
    name = (
        "HiMOHub_visits_"
        + z["key"]
        + "_"
        + z["code"]
        + "_"
        + str(z["row"])
        + "_"
        + seq["id"]
        + "_"
        + scope
        + ".tsv"
    )
    return name, "text/tab-separated-values; charset=utf-8", _stream(z, seq, scope)


def endpoint(h, u, quality):
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=6)
        d = dict(args)
        name = u.path[len(PREFIX) :]
        fields = {"key", "idx", "code", "gene"}
        if name == "records.tsv":
            fields.update(("sequence", "scope"))
        if (
            name not in ("visits.json", "records.tsv")
            or d.keys() != fields
            or len(d) != len(args)
            or u.fragment
        ):
            raise ValueError
        if not all(v.strip() and v.isprintable() and len(v) <= 96 for v in d.values()):
            raise ValueError
        if not supports(d["key"], d["idx"]):
            raise ValueError
        with h.server.throttle:
            if name == "visits.json":
                return h.js(query(d))
            zipped, plain = quality(h.headers)
            if not (zipped or plain):
                return h.send(406, "Select a supported encoding.")
            title, mime, parts = download(d)
            if zipped:
                from transport370 import compress

                parts = compress(parts)
            return h.stream(title, mime, parts, encoding370="gzip" if zipped else "identity")
    except (ValueError, KeyError, LookupError):
        return h.send(400, "Choose a study, pair and measured gene.")


def server_patch(src, once):
    tag = "   if p.startswith('/api/retention401/'):"
    return once(
        src,
        tag,
        "   if p.startswith('/api/serial407/'):\n    import serial407\n    return serial407.endpoint(self,u,quality252)\n"
        + tag,
    )


def build(out, source=None):
    source = Path(source) if source else D.parents[1] / "HiMOHub_step405/public/bk31.js"
    text = source.read_text()
    tag = "         const sub=add(body,'details',null,'border-block:1px solid #b5cde1;margin:.55rem 0;padding:.45rem 0')\n         sub.dataset.repeat399=''"
    if text.count(tag) != 1:
        raise ValueError("Missing or repeated follow-up block")
    (Path(out) / "bk31.js").write_text(
        text.replace(tag, (D / "visits.js").read_text() + "\n" + tag)
    )
