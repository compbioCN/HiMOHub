"""Compute tissue-independent PCs and k-means clusters for every spatial section."""

from pathlib import Path
import csv, json, re, traceback, multiprocessing as mp
import numpy as np, scipy.sparse as sp
from scipy.linalg import eigh
from scipy.cluster.vq import kmeans2
from scipy.spatial.distance import cdist

H = Path(__file__).resolve().parent
D = H / "data"
S = H / "sections"


def work(k):
    dest = D / k / "linked.npz"
    if dest.exists():
        return
    p = S / k
    rng = np.random.default_rng(3198)
    with np.load(p / "map.npz") as z:
        dep = z["depth"].astype("f")
    lab = np.load(p / "genes.npy")
    g = len(lab)
    n = len(dep)
    X = sp.csc_matrix(
        tuple(np.load(p / (t + ".npy"), mmap_mode="r") for t in ["data", "ind", "ptr"]),
        shape=(n, g),
    )
    ok = np.asarray([not re.match("^(MT-|RPS[0-9]|RPL[0-9]|MALAT1$)", q, re.I) for q in lab])
    freq = np.diff(X.indptr)
    choose = np.flatnonzero(ok & (freq >= 5))

    def lognorm(Z):
        Z.data = np.log1p(Z.data.astype("f") * (1e4 / dep[Z.indices]))
        return Z

    var = np.zeros(g)
    for ix in np.array_split(choose, 1 + len(choose) // 384):
        if not len(ix):
            continue
        A = lognorm(X[:, ix])
        means = np.add.reduceat(A.data, A.indptr[:-1], dtype="d") / n
        var[ix] = np.add.reduceat(A.data * A.data, A.indptr[:-1], dtype="d") / n - means**2
    h = np.argsort(-var, kind="stable")[:512]
    h = h[var[h] > 1e-8]
    assert len(h) > 5
    Z = lognorm(X[:, h])
    mu = Z.mean(axis=0, dtype="d").A1
    C = (Z.T.astype("d") @ Z).toarray() / n - np.outer(mu, mu)
    w, v = eigh(C, subset_by_index=[len(h) - min(10, len(h)), len(h) - 1])
    w = w[::-1].copy()
    v = v[:, ::-1].copy()
    v *= np.sign(v[np.abs(v).argmax(0), np.arange(len(w))])
    points = (Z @ v - mu @ v).astype("f")
    count = max(2, min(7, n // 150))
    idx = np.sort(rng.choice(n, 30000, replace=False)) if n > 30000 else np.arange(n)
    best = None
    for _ in range(3):
        a = points[idx]
        centers, clusters = kmeans2(a, count, iter=22, minit="++", seed=rng)
        score = np.sum((a - centers[clusters]) ** 2)
        if best is None or score < best[0]:
            best = (score, centers)
    c = best[1]
    idx = cdist(points, c).argmin(1)
    rank = np.argsort(-np.bincount(idx, minlength=count), kind="stable")
    groups = np.argsort(rank)[idx].astype("u1")
    assert groups.max() >= 1 and np.isfinite(points).all()
    np.savez(
        dest.with_name("link_build.npz"),
        pc=points,
        cluster=groups,
        axis=w / C.trace(),
        load=v,
        columns=h,
        mean=mu,
        centers=c[rank],
    )
    dest.with_name("link_build.npz").replace(dest)
    print(k, n, len(h), groups.max() + 1, *np.round(w[:2] / C.trace(), 4), flush=True)


def task(k):
    try:
        work(k)
    except Exception:
        print("FAILED", k, flush=True)
        traceback.print_exc()


if __name__ == "__main__":
    ids = sorted(
        list(csv.DictReader(open(H / "coverage.tsv"), delimiter="\t")),
        key=lambda t: -int(t["n"]) * min(int(t["genes"]), 1000),
    )
    with mp.get_context("fork").Pool(5) as pool:
        pool.map(task, [r["id"] for r in ids], chunksize=1)
