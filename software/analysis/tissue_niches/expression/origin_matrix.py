"""Archival log-scale diagnostic only. See origin_linear.py for all public estimates."""

from matrix import *
import json
from multiprocessing import Pool

p = W / "perstudy"
F = R / "reference_atlas"
u = pd.read_table(p / "units.tsv").query("id==68 and keep>0").copy()
assert u.project.eq("GEO/GSE282122").all() and u.scale.eq("counts").all()
u["unit_id"] = u.matrix.str.split("/").str[2]
meta = pd.read_table(F / "rescue/ibd_unit_map.tsv").set_index("unit_id")
assert meta.index.is_unique and u.unit_id.isin(meta.index).all()
u = u.join(meta, on="unit_id")
b = p / "data/68"
d = np.load(b / "cell.npz")
cats = json.loads((p / "categories.json").read_text())
cluster = d["cluster"]
lineage = d["lineage"]
assert cluster.min() >= 0 and lineage.min() >= 0
sel = np.load(F / "release/analysis_rows.npy", mmap_mode="r")
jj = np.concatenate([sel[a:z] for a, z in zip(u.a, u.b)])
assert (
    len(sel) == 23031807
    and len(jj) == 746981
    and np.array_equal(d["row"], jj)
    and np.array_equal(d["unit"], np.repeat(u.index, u.keep))
)
assert (np.searchsorted(sel, u.start) == u.a).all() and (np.searchsorted(sel, u.stop) == u.b).all()
ann = pd.read_table(W / "design/public/clusters.tsv").set_index("cluster")
assert len(ann) == 258 and ann.profiles.sum() == 23031807
for i in np.unique(cluster):
    assert np.unique(lineage[cluster == i]).size == 1
    assert cats["lineage"][lineage[cluster == i][0]] == ann.loc[cats["cluster"][i], "lineage"]
gn = (p / "genes.txt").read_text().splitlines()
targets = "|".join(
    catalog.loc[catalog.short.isin(["IL4I1 / IDO1", "Immunoglobulin"]), "genes"]
).split("|")
ix = [gn.index(t) for t in targets]
cv = np.load(p / "cover.npy", mmap_mode="r")
assert len(ix) == 36 and cv[np.ix_(u.index, ix)].all()


def one(r):
    h = b / str(r.Index)
    cn, labels, n = np.unique(
        cluster[r.local : r.local + r.keep], return_inverse=True, return_counts=True
    )
    labels = labels.ravel()
    ptr = np.load(h / "ptr.npy")
    rows = np.load(h / "row.npy", mmap_mode="r")
    v = np.load(h / "value.npy", mmap_mode="r")
    assert ptr[-1] == len(rows) == len(v) and rows.max() < len(labels)
    depth = np.bincount(rows, weights=v, minlength=len(labels))
    out = pd.DataFrame(
        {
            "cluster": np.array(cats["cluster"])[cn],
            "cells": n,
            "depth": np.bincount(labels, weights=depth),
        }
    )
    out["unit"] = r.Index
    for k, i in enumerate(ix):
        sl = slice(ptr[i], ptr[i + 1])
        out[targets[k]] = np.bincount(labels[rows[sl]], weights=v[sl], minlength=len(n))
    tot = np.load(h / "stats.npz")["s"]
    np.testing.assert_allclose(out[targets].sum(), tot[ix])
    np.testing.assert_allclose(out.depth.sum(), tot.sum())
    return out


if __name__ == "__main__":
    with Pool(4) as pool:
        rows = pool.map(one, [SimpleNamespace(**r._asdict()) for r in u.itertuples()])
    out = (
        pd.concat(rows, ignore_index=True)
        .join(u[["donor", "site", "diagnosis", "treatment", "inflammation", "arm"]], on="unit")
        .join(ann[["lineage", "name"]], on="cluster")
    )
    out.to_pickle(Q / "counts.pkl")
    print(
        out.groupby(["arm", "treatment"], dropna=False).agg(
            {"cells": "sum", "unit": "nunique", "donor": "nunique"}
        )
    )
    print(
        out[out.treatment.eq("Pre")]
        .groupby("lineage")[
            [
                "cells",
                "IL4I1",
                "IDO1",
                "LYZ",
                "MMP1",
                "CCL22",
                "VMO1",
                "IGHG1",
                "DUOX2",
                "S100A8",
                "LCN2",
            ]
        ]
        .sum()
        .to_string()
    )
