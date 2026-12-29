from stage import *
import pandas as pd
import numpy as np
from scipy import sparse as sp

src = []
for f in selected:
    if not fs[f]["name"].endswith("_count_matrix.csv.gz"):
        continue
    with gzip.open(C / f, "rt") as h:
        b = next(h).rstrip().split(",")[1:]
    t = pd.read_csv("units/" + f + "/obs.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    src.append(
        pd.DataFrame(
            dict(
                barcode=[b[int(j)].split("-")[0] for j in t.row],
                file_extra=f,
                row_extra=np.arange(len(t)),
                name_extra=fs[f]["name"],
            )
        )
    )
a = pd.concat(src, ignore_index=True)
b = pd.read_pickle("../technical/.tmp/tech_barcoded.pkl")
q = {
    v["unit"]: v["file_id"]
    for v in read("../meta/library_qc.tsv")
    if v["project"] == "GEO/GSE244515"
}
b = b[b.unit.isin(q)].copy()
b["file_tech"] = b.unit.map(q)
b["name_tech"] = b.file_tech.map(lambda f: rows[f]["name"])
d = a.merge(b, on="barcode")
g = d.groupby(["name_extra", "name_tech"]).size()
g = g[g >= 200].sort_values(ascending=False).reset_index(name="shared")
print(g, flush=True)
v = g.merge(d, on=["name_extra", "name_tech"])
if len(v):
    v[["file_extra", "row_extra", "unit", "row", "file_tech"]].to_csv(
        "oral_pairs.tsv.gz", sep="\t", index=False
    )
    g.to_csv("oral_check.tsv", sep="\t", index=False)
