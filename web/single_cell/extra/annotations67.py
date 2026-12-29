"""Regenerate marker support, leading atlas proportions and composition for every group."""

from pathlib import Path
import sys, os, multiprocessing as mp, json, csv

OUT = Path(__file__).resolve().parent
SOURCE = OUT.parents[1] / "cellular_landscape/cellstate/annotation.py"
sys.path[:0] = [str(OUT.parent), str(SOURCE.parent)]
import groups67 as g
import common

common.DATA = OUT / "cellstate/data"
common.P = OUT.parent / "markers"
common.subtitles = [
    dict(subtypes=[dict(a, key=", ".join(a["keys"])) for a in g.rows(i, "subtype")])
    for i in range(260)
]
ns = {"__file__": str(SOURCE), "__name__": "offline"}
text = SOURCE.read_text()
for old, new in [
    ("cl['label'].split(' · ',1)[1]", "cl['label']"),
    ("cluster='L'+str(j+1)", "cluster=cl['label']"),
    (
        "local=v['local'];lin=v['lineage'];sub=v['subtype']",
        "local=v['local'].astype('i');lin=v['lineage'].astype('i');sub=v['subtype'].astype('i')",
    ),
    ("u=N;v=n-N if par is None else lN[par]-N", "u=N;v=n-N if par is None else int(lN[par])-N"),
]:
    assert old in text
    text = text.replace(old, new)
exec(compile(text, str(SOURCE), "exec"), ns)


def one(i):
    try:
        m = ns["work"](i)
        a = json.loads((common.target(i) / "annotation.json").read_text())
        for k, rows in a.items():
            assert [(r["label"], r["n"]) for r in rows] == [
                (r["label"], r["n"]) for r in g.rows(i, k)
            ]
            for row in rows:
                assert all(
                    t["n"] >= 5
                    and t["other"] >= 5
                    and t["pct"] >= 10
                    and t["pct"] >= t["background_pct"]
                    for t in row["support"]
                )
        return m
    except Exception as ex:
        raise RuntimeError(i) from ex


if __name__ == "__main__":
    os.umask(0o077)
    with mp.get_context("fork").Pool(10) as pool:
        rows = pool.map(one, range(260))
    assert sum(r["n"] for r in rows) == 23031807
    with (OUT / "cellstate/annotation_audit.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print("Projects", len(rows), "Profiles", sum(r["n"] for r in rows))
