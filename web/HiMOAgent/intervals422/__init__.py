"""One public assay, sequence, visit interval and donor selection per export."""

from pathlib import Path
from urllib.parse import parse_qsl
import numpy as np
import serial407 as serial
import long396 as src
from workflows356 import replace

FIELDS = "project key comparison sequence scope earlier later earlier_n later_n paired_n gene median_individual_change paired_earlier_median paired_later_median difference_of_paired_medians difference_of_measured_medians summary_order_shift coverage_shift summary_sign coverage_sign scale source_sha256".split()


def select(d):
    if not serial.supports(d["key"], d["idx"]) or d["scope"] not in serial.SCOPE:
        raise ValueError
    md, r = src._pick(d)
    meta = serial._catalog()[md["key"]]
    p = meta["plans"][r["code"]]
    lookup = {str(j - 1) + "-" + str(j): (j - 1, j) for j in range(1, len(meta["visits"]))}
    lookup[f"{p['second']}-{p['first']}"] = (p["second"], p["first"])
    a, b = lookup[d["interval"]]
    cols = []
    for sub in meta["subjects"]:
        c = sub["columns"]
        if sub["arm"] != r["arm"] or (r["maintenance"] and sub["maintenance"] != r["maintenance"]):
            continue
        if serial.SEQS[sub["maintenance"]][0] != d["sequence"]:
            continue
        if d["scope"] == "complete" and None in c:
            continue
        if d["scope"] == "paired" and None in (c[p["first"]], c[p["second"]]):
            continue
        cols.append((c[a], c[b]))
    pairs = [v for v in cols if None not in v]
    if not pairs:
        raise ValueError
    x, y = zip(*pairs)
    l = [i for i, j in cols if i is not None]
    h = [j for i, j in cols if j is not None]
    header = [
        md["project"],
        md["key"],
        d["code"],
        d["sequence"],
        d["scope"],
        meta["visit_codes"][a],
        meta["visit_codes"][b],
        len(l),
        len(h),
        len(x),
    ]
    names, _, matrix = src._matrix(md["key"])
    return header, names, matrix, (x, y, l, h), [r["scale"], md["data_sha256"]]


def chunks(source):
    head, names, matrix, cols, tail = source
    for j in range(0, len(names), 512):
        block = matrix[j : j + 512]
        x, y, l, h = (block[:, c] for c in cols)
        mid = lambda t: np.median(t, axis=1)
        personal = mid(y - x)
        start, end = mid(x), mid(y)
        paired = end - start
        total = (
            mid(h) - mid(l) if len(l) != len(cols[0]) or len(h) != len(cols[0]) else paired.copy()
        )
        values = np.column_stack(
            [personal, start, end, paired, total, paired - personal, total - paired]
        )
        if not np.isfinite(values).all():
            raise ValueError("Incomplete matrix")
        yield j, values


def sign(x, y):
    if abs(x) < 1e-12 or abs(y) < 1e-12:
        return "zero"
    return "opposite" if (x > 0) != (y > 0) else "same"


def stream(source):
    head, names, _, _, tail = source
    yield src._line(FIELDS)
    for j, v in chunks(source):
        yield b"".join(
            src._line(
                [*head, names[j + i], *row, sign(row[0], row[3]), sign(row[3], row[4]), *tail]
            )
            for i, row in enumerate(v.tolist())
        )


def endpoint(h, u, quality):
    try:
        kv = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=6)
        d = dict(kv)
        if (
            h.command != "GET"
            or u.fragment
            or d.keys() != set("idx key code sequence scope interval".split())
        ):
            raise ValueError
        if not all(0 < len(v) <= 96 and v.isprintable() for v in d.values()):
            raise ValueError
        zipped, plain = quality(h.headers)
        if not (zipped or plain):
            return h.send(406, "Choose a supported encoding.")
        with h.server.throttle:
            src422 = select(d)
            name = (
                "_".join(
                    ["HiMOHub", src422[0][1], d["code"], d["sequence"], d["scope"], d["interval"]]
                )
                + ".tsv"
            )
            parts = stream(src422)
            if zipped:
                from transport370 import compress

                parts = compress(parts)
            return h.stream(
                name,
                "text/tab-separated-values; charset=utf-8",
                parts,
                encoding370="gzip" if zipped else "identity",
            )
    except (LookupError, ValueError, TypeError):
        return h.send(400, "Select a measured interval with at least one paired donor.")


def server_patch(src, once):
    tag = "   if p.startswith('/api/serial407/'):"
    return once(
        src,
        tag,
        "   if p=='/api/intervals422/genes.tsv':\n    import intervals422\n    return intervals422.endpoint(self,u,quality252)\n"
        + tag,
    )


def build(out):
    s = (Path(__file__).resolve().parents[2] / "bulk_assay_controls/public/bk31.js").read_text()
    tag = "                 if(!v.n){add(block,'div','No paired observations.');continue}"
    s = replace(
        s,
        tag,
        tag
        + """
                 const fields422=new URLSearchParams({...base,code:z.code,sequence:seq.id,scope:scope.value,interval:v.a+'-'+v.b})
                 const download422=link(block,'All genes TSV ↓','/api/intervals422/genes.tsv?'+fields422)
                 download422.dataset.export422=''
                 download422.style.cssText='display:inline-block;margin:0 .45rem .25rem;font-weight:600'
                 download422.title='Paired and visit medians for this interval and donor group'""",
    )
    (out / "bk31.js").write_text(s)
