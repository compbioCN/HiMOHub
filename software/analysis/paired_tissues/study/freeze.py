"""Freeze within-study strata. All row vectors are from the named reference release."""

from perstudy import service as s
from pathlib import Path
import h5py, json, os, numpy as np, pandas as pd
from multiprocessing import Pool

W = Path(__file__).resolve().parent
D = W.parents[1] / "reference_atlas/release"
out = W / "index"
out.mkdir(exist_ok=True)
r = np.load(D / "analysis_rows.npy")
assert len(r) == 23031807 and np.all(np.diff(r) > 0)
with h5py.File(D / "HiMOHub.h5ad", "r") as h:
    d = h["obs/donor/codes"][:][r].astype("i4")
    d[np.isin(d, np.flatnonzero(h["obs/donor/categories"].asstr()[:] == ""))] = -1
    ref = h["obs/reference_class/codes"][:][r]
    refs = h["obs/reference_class/categories"].asstr()[:].tolist()
    project = h["obs/project/codes"][:][r]
    assert len(d[d >= 0]) == 15801573


def index(i):
    info = s.info(i)
    u = s._UNITS[i]
    folder = out / str(i)
    folder.mkdir(exist_ok=True)
    with np.load(s.path(i) / "cell.npz") as f:
        rows = f["row"]
        ix = np.searchsorted(r, rows)
        assert np.array_equal(rows, r[ix]) and (project[ix] == i).all()
        assert len(rows) == info["n"] == sum(n for j, o, n in u)
        assert np.all(np.diff(ix) > 0)
        np.save(folder / "verified.npy", ix.astype("u4"))
    ids = d[ix]
    mask = ids >= 0
    reid = np.full(len(ix), -1, dtype="i4")
    reid[mask] = np.unique(ids[mask], return_inverse=True)[1]
    assert len(np.unique(ids[mask])) == info["donors"]
    keys = ["tissue", "disease", "modality", "treatment", "inflammation"]
    with np.load(s.path(i) / "layout.npz") as f:
        codes = np.zeros(len(rows), dtype="i8")
        labels = []
        for k in keys:
            t = [a["label"] for a in info["fields"][k]]
            assert f[k].min() >= 0 and f[k].max() < len(t)
            codes = codes * len(t) + f[k]
            labels.append(t)
        assert ref[ix].min() >= 0
        keys += ["reference"]
        labels.append(refs)
        a, b = np.unique(codes * len(refs) + ref[ix], return_inverse=True)
        line = f["lineage"].astype("i2")
        sub = f["subtype"].astype("i2")
        assert line.min() == 0 and sub.min() == 0
        parent = np.full(len(info["fields"]["subtype"]), -1, "i2")
        parent[sub] = line
        assert (parent[sub] == line).all()
        np.savez(folder / "index.npz", lineage=line, subtype=sub, group=b.astype("i4"), unit=reid)
    groups = []
    dimensions = tuple(map(len, labels))
    for j, nums in enumerate(zip(*np.unravel_index(a, dimensions))):
        item = dict(zip(keys, [z[t] for z, t in zip(labels, nums)]))
        m = b == j
        p = m & mask
        groups.append(
            dict(
                group=j,
                **item,
                profiles=int(m.sum()),
                linked=int(p.sum()),
                donors=len(np.unique(reid[p])),
            )
        )
    h = dict(
        id=i,
        project=info["project"],
        profiles=len(rows),
        donors=info["donors"],
        linked=int(mask.sum()),
        groups=groups,
        parents=parent.tolist(),
    )
    (folder / "info.json").write_text(json.dumps(h))
    return {k: v for k, v in h.items() if k not in ("parents", "groups")} | dict(
        groups=len(groups), blocks_3plus=sum(z["donors"] >= 3 for z in groups)
    )


if __name__ == "__main__":
    with Pool(5) as pool:
        data = pd.DataFrame(pool.map(index, list(range(260))))
    seen = np.zeros(len(r), "u1")
    for i in data.id:
        p = out / str(i) / "verified.npy"
        seen[np.load(p)] += 1
    assert seen.min() == seen.max() == 1
    data.to_csv(W / "coverage.tsv", sep="\t", index=False)
    print(data.sum(numeric_only=True))
    allgroups = pd.DataFrame(
        [
            z | {"id": i}
            for i in data.id
            for z in json.loads((out / str(i) / "info.json").read_text())["groups"]
        ]
    )
    allgroups.to_csv(W / "groups.tsv", index=False, sep="\t")
    print(allgroups.sort_values("donors", ascending=False).head(6))
