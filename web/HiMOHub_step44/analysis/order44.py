"""Exploratory, within-lineage & site distances in study PCA space. Never interpreted as a measured time axis."""

from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix, csgraph
from perstudy import service as sc

BASE = Path(__file__).resolve().parent / "paths"


def fields(i):
    with np.load(sc.path(i) / "layout.npz") as a:
        return {k: a[k].astype("i4") for k in ("tissue", "modality", "lineage", "subtype", "local")}


def panels(i):
    d = fields(i)
    f = sc.info(i)["fields"]
    codes = (d["lineage"] * len(f["tissue"]) + d["tissue"]) * len(f["modality"]) + d["modality"]
    menu = []
    for code, n in enumerate(np.bincount(codes)):
        if n < 60:
            continue
        mask = codes == code
        lin, t, m = [int(d[k][np.argmax(mask)]) for k in ("lineage", "tissue", "modality")]
        x = dict(lin=lin, t=t, m=m, n=int(n))
        for k in ["subtype", "local"]:
            a = np.bincount(d[k][mask])
            keys = np.flatnonzero(a >= 12)
            if len(keys) >= 2:
                x.update(
                    level=k,
                    groups=[
                        dict(index=int(j), label=f[k][j]["label"], n=int(a[j]))
                        for j in sorted(keys, key=lambda j: -a[j])
                    ],
                )
                menu.append(x)
                break
    return sorted(menu, key=lambda r: (r["level"] != "subtype", -r["n"]))


def make_graph(i, p):
    d = fields(i)
    labels = d[p["level"]]
    sel = np.flatnonzero(
        (d["lineage"] == p["lin"]) & (d["tissue"] == p["t"]) & (d["modality"] == p["m"])
    )
    # Include rare endpoint groups. Sample remaining cells without replacement.
    if len(sel) > 3500:
        rng = np.random.default_rng(i + 44000)
        keep = np.concatenate(
            [
                rng.choice(v, min(len(v), 20), replace=False)
                for j in np.unique(labels[sel])
                if len(v := sel[labels[sel] == j]) >= 12
            ]
        )
        sel = np.sort(
            np.r_[keep, rng.choice(np.setdiff1d(sel, keep), 3500 - len(keep), replace=False)]
        )
    pc = np.load(sc.path(i) / "pca.npy", mmap_mode="r")[sel].astype("f8")
    dist, ix = cKDTree(pc).query(pc, k=min(16, len(sel) - 1))
    a = np.repeat(np.arange(len(sel)), ix.shape[1])
    b = ix.ravel()
    w = dist.ravel()
    radius = dist[:, -1]
    good = (a != b) & (w <= np.maximum(1e-8, np.minimum(radius[a], radius[b]) * 1.5))
    graph = csr_matrix((np.maximum(w[good], 1e-7), (a[good], b[good])), shape=(len(pc), len(pc)))
    graph = graph.maximum(graph.T)
    _, components = csgraph.connected_components(graph, directed=False)
    # Only permit starts with meaningful support in a single shared component.
    keep = components == np.bincount(components).argmax()
    sub = labels[sel]
    ok = [g["index"] for g in p["groups"] if ((sub == g["index"]) & keep).sum() >= 8]
    if len(ok) < 2 or keep.sum() < max(0.6 * len(sel), 50):
        raise ValueError("Choose a population with connected states.")
    return graph, pc, sub, sel, ok


def compute(i, p):
    graph, pc, sub, sel, ok = make_graph(i, p)
    out = {}
    for key in ok:
        idx = np.flatnonzero(sub == key)
        # Choose roots in the dense part of the same connected component.
        components = csgraph.connected_components(graph, directed=False)[1]
        idx = idx[components[idx] == np.bincount(components).argmax()]
        score = ((pc[idx] - pc[idx].mean(0)) ** 2).sum(axis=1)
        roots = idx[np.argsort(score)[: min(12, max(2, len(idx) // 20))]]
        raw = csgraph.dijkstra(graph, directed=False, indices=roots, min_only=True)
        good = np.isfinite(raw)
        out["t" + str(key)] = (raw[good] / raw[good].max()).astype("f")
    with np.load(sc.path(i) / "layout.npz") as f:
        out.update(x=f["x"][sel[good]], y=f["y"][sel[good]], ix=sel[good], labels=sub[good])
    return out


@lru_cache(maxsize=18)
def stored(i, j):
    import json

    if not 0 <= i < len(sc._STUDIES) or j < 0:
        raise ValueError("Invalid project or population.")
    p = json.loads((BASE / f"{i}.json").read_text())[j]
    if (BASE / f"{i}-{j}.npz").exists():
        with np.load(BASE / f"{i}-{j}.npz") as f:
            return p, {k: f[k] for k in f.files}
    return p, compute(i, p)


def query(d):
    import json

    i = int(d["id"])
    if not 0 <= i < len(sc._STUDIES):
        raise ValueError("Invalid study.")
    if d["view"] == "order_info":
        return json.loads((BASE / f"{i}.json").read_text())
    j = int(d.get("panel", 0))
    p, data = stored(i, j)
    roots = [x for x in p["groups"] if "t" + str(x["index"]) in data]
    root = int(d.get("root", roots[0]["index"]))
    if "t" + str(root) not in data:
        raise ValueError("Select a start in the connected graph.")
    t = data["t" + str(root)]
    a = {
        "x": data["x"].tolist(),
        "y": data["y"].tolist(),
        "time": t.tolist(),
        "roots": roots,
        "root": root,
        "labels": data["labels"].tolist(),
        "bins": [],
        "n": p["n"],
    }
    gene = d.get("gene", "").strip().upper()
    if gene:
        vals = sc.parse(dict(gene=gene))
        if len(vals) != 1:
            raise ValueError("Select a single gene.")
        expr = sc.values(i, vals)[:, 0][data["ix"]]
        if not np.isfinite(expr).any():
            raise ValueError("Gene not measured in this population.")
        a["expression"] = [None if not np.isfinite(x) else float(x) for x in expr]
    for h in range(10):
        mask = np.minimum(9, (t * 10).astype("i")) == h
        row = dict(start=h / 10, end=(h + 1) / 10, n=int(mask.sum()))
        if gene:
            q = expr[mask & np.isfinite(expr)]
            row.update(measured=len(q), mean=float(q.mean()) if q.size else None)
        a["bins"].append(row)
    return a


if __name__ == "__main__":
    import json, sys

    BASE.mkdir(exist_ok=True)
    for i in range(len(sc._STUDIES)):
        menu = panels(i)
        while menu:
            try:
                arr = compute(i, menu[0])
                break
            except ValueError:
                menu.pop(0)
        print(i, len(menu), len(arr["ix"]) if menu else 0, flush=True)
        if menu:
            np.savez_compressed(BASE / f"{i}.npz", **arr)
        (BASE / f"{i}.json").write_text(json.dumps(menu))
