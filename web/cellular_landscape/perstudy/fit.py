"""Fit each project's HVGs, PCA, nearest-neighbor graph and UMAP, separately from the atlas coordinates."""

import os, time, sys, traceback, ctypes as ct, multiprocessing as mp, json, random, re, gc

os.environ["NUMBA_NUM_THREADS"] = "1"
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.linalg import eigh
import igraph as ig
from umap.umap_ import fuzzy_simplicial_set, simplicial_set_embedding, find_ab_params
from threadpoolctl import threadpool_limits

threadpool_limits(1)
H = Path(__file__).resolve().parent
os.chdir(H)
D = H.parents[1] / "reference_atlas"
u = pd.read_table("units.tsv", dtype={"unit": str}).query("keep>0")
g = np.array(Path("genes.txt").read_text().splitlines())
c = np.load("cover.npy", mmap_mode="r")
studies = json.load(open("studies.json"))
cats = json.load(open("categories.json"))
sub = (
    pd.read_table("../../program_catalog/portal/derived/clusters.tsv")
    .set_index("cluster")
    .name.to_dict()
)
lin = (
    pd.read_table("../../program_catalog/core/data/map_key.tsv")
    .query('map=="all"')
    .set_index("id")
    .label.to_dict()
)
nn = ct.CDLL(str(D / "scripts/nn.so"))
nn.build.restype = ct.c_void_p
lib = ct.CDLL(str(H / "grouped.so"))


def addr(z):
    return ct.c_void_p(z.ctypes.data)


def embedding(X, id):
    n, p = X.shape
    rng = np.random.RandomState(1618 + id)
    ix = np.sort(rng.choice(n, min(n, 20000), replace=False))
    Xl = np.ascontiguousarray(X[ix], "f")
    k = min(18, max(5, len(ix) // 4))
    graph_ptr = ct.c_void_p(nn.build(len(ix), p, addr(Xl), 65))

    def query(q, k):
        neigh = np.full((len(q), k), -1, "i4")
        dist = np.ones_like(neigh, "f")
        nn.query(graph_ptr, len(q), p, k, addr(q), addr(neigh), addr(dist))
        assert neigh.min() >= 0 and neigh.max() < len(ix)
        return neigh, np.sqrt(np.maximum(dist, 0))

    near, dist = query(Xl, k)
    G, _, _ = fuzzy_simplicial_set(Xl, k, rng, "euclidean", knn_indices=near, knn_dists=dist)
    G = G.tocsr()
    G.eliminate_zeros()
    W = sp.triu(G, k=1).tocoo()
    Q = ig.Graph(n=len(ix), edges=np.column_stack([W.row, W.col]), directed=False)
    ig.set_random_number_generator(random.Random(1618 + id))
    loc = np.asarray(
        Q.community_leiden(
            objective_function="modularity", weights=W.data.tolist(), resolution=0.8, n_iterations=4
        ).membership,
        dtype="i4",
    )
    a, b = find_ab_params(1, 0.22)
    xy0 = simplicial_set_embedding(
        Xl,
        G.copy(),
        2,
        1.0,
        a,
        b,
        1.0,
        5,
        180,
        "pca",
        rng,
        "euclidean",
        {},
        False,
        {},
        False,
        parallel=False,
        verbose=False,
        compatibility_layout=True,
    )[0]
    assert np.isfinite(xy0).all()
    xy = np.empty((n, 2), "f")
    xy[ix] = xy0
    lab = np.empty(n, "i4")
    lab[ix] = loc
    left = np.setdiff1d(np.arange(n), ix, assume_unique=True)
    for j in range(0, len(left), 40000):
        m = left[j : j + 40000]
        nei, d = query(np.ascontiguousarray(X[m], "f"), 10)
        w = np.exp(-3 * (d - d[:, [0]]) / np.maximum(d[:, [-1]] - d[:, [0]], 1e-6))
        w /= w.sum(1, keepdims=True)
        weighted = np.zeros((len(m), int(loc.max() + 1)), "f")
        for z in range(w.shape[1]):
            weighted[np.arange(len(m)), loc[nei[:, z]]] += w[:, z]
        lab[m] = weighted.argmax(1)
        xy[m] = (w[:, :, None] * xy0[nei]).sum(1)
    nn.release(graph_ptr)
    return xy, lab, ix


def matrix(folder):
    return tuple(np.load(folder / (k + ".npy"), mmap_mode="r") for k in ["ptr", "row", "value"])


def pick(z, folder, n):
    S = np.zeros(len(g), "d")
    Q = S.copy()
    N = S.copy()
    Meas = S.copy()
    for r in z.itertuples():
        with np.load(folder / str(r.Index) / "stats.npz") as m:
            S += m["s"]
            Q += m["q"]
            N += m["n"]
            Meas += c[r.Index] * r.keep
    mean = S / np.maximum(Meas, 1)
    var = np.maximum(Q / np.maximum(Meas, 1) - mean**2, 0)
    valid = np.where(
        (Meas >= n * 0.9)
        & (N >= min(30, max(2, n // 500)))
        & (var > 1e-6)
        & np.array([not re.match("^(MT-|RPS[0-9]|RPL[0-9])", v) for v in g])
    )[0]
    if len(valid) < 80:
        valid = np.where((Meas >= n * 0.5) & (var > 1e-6) & (N >= 2))[0]
    assert len(valid) > 8, (len(valid), n)
    sc = np.full(len(g), -np.inf)
    raw = np.log1p(20 * var / np.maximum(mean, 0.001))
    for v in np.array_split(valid[mean[valid].argsort()], min(24, len(valid) // 8)):
        sc[v] = (raw[v] - np.median(raw[v])) / (raw[v].std() + 0.001)
    hv = valid[np.argsort(-sc[valid])[:768]].astype("i4")
    np.savez(folder / "genes.npz", hvg=hv, score=sc, sum=S, variance=var, detect=N, measured=Meas)
    return hv, mean, var, Meas, N


def project(z, folder, n, hv, mu, var):
    d = len(hv)
    X = np.zeros((n, d), "f")
    for r in z.itertuples():
        ptr, rr, v = matrix(folder / str(r.Index))
        assert (
            ptr.dtype == "int32"
            and rr.dtype == "int32"
            and v.dtype == "float32"
            and int(ptr[-1]) == len(rr) == len(v)
        )
        A = X[r.local : r.local + r.keep]
        lib.scatter(len(g), addr(ptr), addr(rr), addr(v), addr(hv), d, addr(A))
        A[:, ~c[r.Index, hv]] = mu[hv[~c[r.Index, hv]]]
        np.subtract(A, mu[hv].astype("f"), out=A)
        np.divide(A, (var[hv].astype("f") + 0.02) ** 0.5, out=A)
        np.clip(A, -10, 10, out=A)
    G = np.zeros((d, d), "d")
    m = X.mean(0, dtype="d").astype("f")
    for j in range(0, n, 32768):
        x = X[j : j + 32768]
        x -= m
        G += x.T @ x
    pcs = min(24, n - 2, d - 1)
    eig, vec = eigh(G, subset_by_index=(d - pcs, d - 1))
    V = np.ascontiguousarray(vec[:, ::-1], "f")
    Y = np.ascontiguousarray(X @ V, "f")
    np.savez(
        folder / "loadings.npz", hvg=hv, offset=m, loadings=V, eigen=eig[::-1], total=G.trace()
    )
    np.save(folder / "pca.npy", Y)
    return Y


def labels(cell, lab):
    vec = {}
    names = {}
    for key in [
        "lineage",
        "cluster",
        "tissue",
        "arm",
        "modality",
        "disease",
        "treatment",
        "inflammation",
        "local",
    ]:
        vals = lab if key == "local" else cell[key]
        ids, ind, N = np.unique(vals, return_counts=True, return_inverse=True)
        order = np.argsort(-N, kind="stable")
        vec[key] = np.ascontiguousarray(order.argsort()[ind].reshape(-1), "i4")
        if key == "local":
            out = []
            for j, ix in enumerate(order):
                lead = np.bincount(vec["lineage"][vals == ids[ix]]).argmax()
                out.append("L" + str(j + 1) + " · " + names["lineage"][lead])
        else:
            out = [cats[key][i] if i >= 0 else "" for i in ids[order]]
            if key == "lineage":
                out = [lin[v] for v in out]
            if key == "cluster":
                out = [sub[v] for v in out]
            out = [s if s else "Not reported" for s in out]
        names[key] = out
    for v in [names, vec]:
        v["subtype"] = v.pop("cluster")
    return names, vec


def markers(folder, z, names, vec, mean, var, M, N):
    answer = {}
    for name in ["local", "lineage", "subtype"]:
        m = len(names[name])
        vv = vec[name]
        s = np.zeros((len(g), m), "d")
        p = np.zeros_like(s, "i4")
        ns = np.zeros_like(s, "i4")
        for r in z.itertuples():
            ptr, rr, data = matrix(folder / str(r.Index))
            group = vv[r.local : r.local + r.keep]
            lib.grouped(len(g), addr(ptr), addr(rr), addr(data), addr(group), m, addr(s), addr(p))
            ns[c[r.Index], :] += np.bincount(group, minlength=m).astype("i4")
        assert np.all(p.sum(1) == N) and np.all(ns.sum(1) == M)
        assert np.max(abs(s.sum(1) - mean * M)) < 0.0005
        np.savez(folder / (name + "_agg.npz"), s=s.astype("f"), p=p, n=ns)
        result = []
        counts = np.bincount(vv, minlength=m)
        for j, lab in enumerate(names[name]):
            n = ns[:, j]
            other_n = M - n
            mu = s[:, j] / np.maximum(n, 1)
            other = (mean * M - s[:, j]) / np.maximum(other_n, 1)
            delta = mu - other
            frac = p[:, j] / np.maximum(n, 1)
            ok = (
                (n >= 5)
                & (n >= counts[j] * 0.8)
                & (other_n >= 5)
                & (other_n >= (len(vv) - counts[j]) * 0.8)
                & (frac >= 0.10)
                & (delta > 0)
            )
            select = np.where(ok)[0]
            score = delta * np.sqrt(frac) / np.sqrt(var + 0.02)
            for i in select[np.argsort(-score[select])[:25]]:
                result.append(
                    dict(
                        label=lab,
                        gene=str(g[i]),
                        delta=round(float(delta[i]), 4),
                        mean=round(float(mu[i]), 4),
                        pct=round(float(frac[i]) * 100, 2),
                        n=int(n[i]),
                        other=round(float(other[i]), 4),
                    )
                )
        answer[name] = result
    json.dump(answer, open(folder / "markers.json", "w"))


def work(id):
    try:
        start = time.time()
        z = u[u.id == id]
        info = studies[id]
        folder = Path("data") / str(id)
        n = info["n"]
        if (folder / "info.json").is_file():
            return "skip", id
        data = np.load(folder / "cell.npz")
        hv, mu, v, M, N = pick(z, folder, n)
        pc = project(z, folder, n, hv, mu, v)
        print("pca", id, n, round(time.time() - start, 1), time.ctime(), flush=True)
        xy, lab, ix = embedding(pc, id)
        np.save(folder / "anchors.npy", ix)
        names, vec = labels(data, lab)
        np.savez(folder / "layout.npz", x=xy[:, 0], y=xy[:, 1], **vec)
        fields = {
            k: [{"label": t, "n": int(num)} for t, num in zip(names[k], np.bincount(vec[k]))]
            for k in vec
        }
        markers(folder, z, names, vec, mu, v, M, N)
        summary = dict(
            **info,
            ready=True,
            measured=int((M > 0).sum()),
            hvg=len(hv),
            pcs=pc.shape[1],
            landmarks=len(ix),
            clusters=len(names["local"]),
            method="Study-specific PCA, Leiden and UMAP"
            + (" with nearest-neighbor extension" if len(ix) < n else ""),
            fields=fields,
            genes=g[hv[:30]].tolist(),
            input=sorted(z.scale.unique().tolist()),
        )
        json.dump(summary, open(folder / "info.tmp", "w"), allow_nan=False)
        os.replace(folder / "info.tmp", folder / "info.json")
        return "done", id, n, len(ix), len(names["local"]), round(time.time() - start, 1)
    except Exception:
        traceback.print_exc()
        return "error", id


def test():
    print("warming", time.ctime())
    print(embedding(np.random.default_rng(98).normal(size=(123, 12)).astype("f"), 0)[1][:5])
    print("ready", time.ctime())


if __name__ == "__main__":
    test()
    if len(sys.argv) > 2:
        for i in sys.argv[2:]:
            print(work(int(i)))
        sys.exit()
    ids = [
        s["id"]
        for s in sorted(studies, key=lambda s: -s["n"])
        if not Path("data", str(s["id"]), "info.json").exists()
    ]
    print("waiting for", len(ids))
    with mp.get_context("fork").Pool(int(sys.argv[1]), maxtasksperchild=15) as workers:
        results = []
        begin = time.time()
        while ids:
            rd = [
                i
                for i in ids
                if all(
                    Path("data", str(i), str(t), "stats.npz").is_file() for t in u[u.id == i].index
                )
            ]
            if time.time() - begin > 800 and not rd:
                print("timed out waiting for", ids)
                break
            for i in rd:
                ids.remove(i)
                results.append(
                    workers.apply_async(
                        work, (i,), callback=lambda x: print(*x, time.ctime(), flush=True)
                    )
                )
            if ids:
                time.sleep(4)
        for x in results:
            x.get(timeout=500)
    print("completed", time.ctime())
