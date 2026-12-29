"""Build all spatial directed contact tracks, inferential screens and domain summaries."""

from pathlib import Path
import ctypes as ct, json, multiprocessing as mp, traceback, os, sys, csv
import numpy as np, scipy.sparse as sp, scipy.stats as stats
import spatial_service30 as old

H = Path(__file__).resolve().parent
root = H / "data"
root.mkdir(exist_ok=True)
f = ct.CDLL(str(H / "maps.so")).maps
f.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 8 + [ct.c_char_p] + [ct.c_void_p] * 2
f.restype = ct.c_int


def ptr(x):
    assert x.flags.c_contiguous
    return ct.c_void_p(x.ctypes.data)


pairs = old.read(H.parent / "extra30/data/pairs.json")


def build(k):
    p = old.DATA / k
    dst = root / k
    dst.mkdir(exist_ok=True)
    if (dst / "tracks.npz").exists():
        return
    m = old.META[k]
    n = m["n"]
    with np.load(p / "map.npz") as z:
        depth = z["depth"].astype("d")
        bins, block = np.unique(z["block"], return_inverse=True)
        block = block.astype("i4")
    X, rr, pr = old.sparse(p)
    pr = pr.astype("i8")
    G = sp.load_npz(p / "graph.npz")
    assert all(q.dtype == np.int32 for q in [X, rr, G.indptr, G.indices, block])
    names, inv = old.features(k)
    freq = np.diff(pr)
    known = old.read(p / "lr.json")
    positive = [(a, b) for a, b, *_ in known]
    info = set(positive)
    other = [
        tuple(z)
        for z in pairs
        if tuple(z) not in info and all(s in inv for s in "_".join(z).split("_"))
    ]
    use = positive + other
    assert len(use) == m["assayed_pairs"]

    def ind(x):
        v = sorted([inv[s] for s in x.split("_")], key=lambda j: freq[j])
        return v + [-1] * (10 - len(v))

    combos = np.asarray([ind(a) + ind(b) for a, b in use], dtype="i4")
    count = len(use)
    end = np.zeros(count + 1, "i8")
    summary = np.empty((count, 3), "d")
    file = dst / "track.bin"
    assert (
        f(
            n,
            len(bins),
            count,
            *[ptr(x) for x in (X, rr, pr, G.indptr, G.indices, depth, block, combos)],
            str(file).encode(),
            ptr(end),
            ptr(summary),
        )
        == 0
    )
    assert file.stat().st_size == end[-1] * 13
    total, mu, var = summary.T
    np.testing.assert_allclose(
        total[: len(positive)] / G.nnz, [r[5] for r in known], rtol=2e-7, atol=1e-12
    )
    assert np.all(total[len(positive) :] == 0)
    pv = np.ones(count)
    valid = (var > 1e-10) & (total > 0)
    pv[valid] = stats.norm.sf((total[valid] - mu[valid]) / np.sqrt(var[valid]))
    q = stats.false_discovery_control(pv)
    np.savez(
        dst / "new.npz",
        ptr=end,
        p=np.maximum(pv, 1e-300),
        q=np.maximum(q, 1e-300),
        score=total / G.nnz,
        expected=mu / G.nnz,
        sd=var**0.5 / G.nnz,
        names=np.asarray(use),
    )
    (dst / "new.npz").replace(dst / "tracks.npz")
    print(k, count, int((q < 0.05).sum()), end[-1], flush=True)


def worker(k):
    try:
        build(k)
    except Exception:
        print("FAILED", k, flush=True)
        traceback.print_exc()


if __name__ == "__main__":
    ks = sorted(old.META, key=lambda k: -old.META[k]["assayed_pairs"] * old.META[k]["n"])
    with mp.get_context("fork").Pool(9) as pool:
        pool.map(worker, ks, chunksize=1)
