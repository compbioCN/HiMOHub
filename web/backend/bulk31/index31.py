from core import *
import collections


def store(dst, v):
    p = W / (dst + ".tmp")
    p.write_text(json.dumps(v, ensure_ascii=False))
    p.replace(W / dst)


db = {
    str(i): dict(
        idx=i,
        project=r["project"],
        assay=r["assay"],
        matrices=[],
        comparisons=[tests[k].copy() for k in r["tables"] if k in tests],
    )
    for i, r in reg.items()
}
for p in sorted(D.glob("*.json")):
    m = json.loads(p.read_text())
    r = db[str(m["idx"])]
    assert m["project"] == r["project"]
    item = {k: m[k] for k in ["key", "label", "measured", "n", "mapped_genes", "units"]}
    item.update(
        source=m["key"] not in models,
        scores=len(m["scores"]),
        pcs=len(m["pcs"]),
        aligned=m.get("aligned", m["n"]),
        grouped=any(len(x) > 1 for x in m["fields"].values()),
        fields=list(m["fields"]),
    )
    r["matrices"].append(item)
    for v in m["extra"]:
        r["comparisons"].append(dict(**v, matrix=m["key"], scale=m["units"]))
for imp in json.loads((W / "imported.json").read_text()):
    db[str(imp["idx"])]["comparisons"].append(imp)
seen = {}
cols = [
    "idx",
    "assay",
    "project",
    "sources",
    "max_n",
    "models",
    "pca",
    "genesets",
    "grouped",
    "tests",
    "automated",
    "enrichment",
    "rows",
]
with (W / "coverage.tsv").open("w") as f:
    print(*cols, sep="\t", file=f)
    for i, row in db.items():
        m = row["matrices"]
        c = row["comparisons"]
        m.sort(key=lambda x: (not x["source"], -x["n"], -x["mapped_genes"]))
        for y in c:
            y["enrichment"] = len(np.load(W / "tests" / (y["key"] + ".npy"), mmap_mode="r"))
        n = max((r["n"] for r in m), default=None)
        if m or c:
            seen[i] = {
                "n": n,
                "label": " · ".join(
                    w
                    for w in [
                        ((str(len(m)) + " matrices") if len(m) > 1 else "Expression") if m else "",
                        str(len(c)) + (" contrasts" if len(c) > 1 else " contrast") if c else "",
                    ]
                    if w
                ),
            }
        if i in ["750", "751", "752", "753", "769", "770"]:
            seen[i]["label"] = "Array QC only"
        print(
            i,
            row["assay"],
            row["project"],
            sum(t["source"] for t in m),
            n or 0,
            sum(not t["source"] for t in m),
            sum(t["pcs"] >= 2 for t in m),
            sum(t["scores"] > 0 for t in m),
            sum(t["grouped"] for t in m),
            len(c),
            sum("matrix" in t for t in c),
            sum(t["enrichment"] > 0 for t in c),
            sum(t["enrichment"] for t in c),
            sep="\t",
            file=f,
        )
store("index.json", db)
store("coverage.json", seen)
import pandas as pd

z = pd.read_table(W / "coverage.tsv")
print(len(seen), z.iloc[:, 3:].sum(), (z.iloc[:, 3:] > 0).sum(), z[z.max_n == 0].idx.to_list())
