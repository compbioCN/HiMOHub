from cells import *
import pandas as pd

k = next(k for k in profiles["GEO/GSE210395"] if "countMatrix" in files[k]["name"])
gmap = {}
cmap = {}
v = []
for t in pd.read_csv(
    loc(k), compression="gzip", sep="\t", dtype={"counts": "int32"}, chunksize=1500000
):
    g = pd.unique(t.feature)
    c = pd.unique(t.cell)
    for i in g:
        gmap.setdefault(i, len(gmap))
    for i in c:
        cmap.setdefault(i, len(cmap))
    v.append(np.stack([t.cell.map(cmap), t.feature.map(gmap), t.counts], axis=0).astype("i4"))
w = np.concatenate(v, axis=1)
X = sp.coo_matrix((w[2], (w[0], w[1])), shape=(len(cmap), len(gmap))).tocsr()
arm = [
    "control"
    if c.endswith(tuple("SI-GA-B" + str(i) for i in range(1, 5)))
    else "case"
    if c.endswith(tuple("SI-GA-B" + str(i) for i in range(5, 9)))
    else ""
    for c in cmap
]
emit(k, X, list(gmap), list(cmap), extras={"arm": arm})
