"""Public index for two models from one study, preserving all exclusions and both BH families."""

from pathlib import Path
import sys, hashlib, csv, io, gzip, json

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
import expand357 as e, ileum362 as p


def rows():
    genes, offset, models, values = e.RNA._index()
    source = next(v for v in e._models() if v["key"] == "new51_ileum__Total")
    assert source["id"] == 51 and source["donors"] == 36 and source["genes"] == 15996
    all_ = []
    for g in genes:
        m = e.RNA._donor(source, g)
        r = p.query(g)
        assert (
            r["gene"].upper() == g and r["scope"] == p.SCOPE and r["reason"] != "outside_gene_index"
        )
        a = m["effect"]
        b = r["effect"]
        common = a is not None and b is not None
        sign = (
            "same"
            if common and a * b > 0
            else "opposite"
            if common and a * b < 0
            else "zero"
            if common
            else "overall_only"
            if a is not None
            else "paired_only"
            if b is not None
            else "neither"
        )
        all_.append(
            [
                g,
                sign,
                r["reason"] or "tested",
                *(v[k] for v in (m, r) for k in ["effect", "lo", "hi", "p", "q"]),
            ]
        )
    return sorted(
        all_, key=lambda x: (x[7] if x[7] != None else 2, x[6] if x[6] != None else 2, x[0])
    )


fields = [
    "gene",
    "comparison",
    "paired_status",
    *[
        f"{name}_{k}"
        for name in ["CD_vs_healthy", "inflamed_vs_adjacent"]
        for k in ["log2FC", "ci95_low", "ci95_high", "P", "BH_q"]
    ],
]


def report(a):
    from collections import Counter

    s = {}
    for name, k in [
        ("all", 0),
        ("overall_q", 7),
        ("paired_q", 12),
        ("overall_P", 6),
        ("paired_P", 11),
        ("both_P", -1),
    ]:
        z = [
            r
            for r in a
            if k == 0
            or (k == -1 and all(r[j] != None and r[j] < 0.05 for j in (6, 11)))
            or (k > 0 and r[k] != None and r[k] < 0.05)
        ]
        s[name] = dict(n=len(z), **dict(Counter(r[1] for r in z)))
    return s


if __name__ == "__main__":
    a = rows()
    assert (
        len(a) == 25870
        and sum(r[3] is not None for r in a) == 15996
        and sum(r[8] is not None for r in a) == 15771
    )
    buf = io.StringIO()
    c = csv.writer(buf, delimiter="\t", lineterminator="\n")
    c.writerow(fields)
    c.writerows(a)
    raw = buf.getvalue().encode()
    gz = gzip.compress(raw, compresslevel=5, mtime=0)
    (D / "GSE266616_ileum_both.tsv.gz").write_bytes(gz)
    s = dict(
        summary=report(a),
        sha256=hashlib.sha256(gz).hexdigest(),
        text=hashlib.sha256(raw).hexdigest(),
        size=len(raw),
        gzip=len(gz),
    )
    (D / "summary.json").write_text(json.dumps(s, indent=1) + "\n")
    print(s)
