"""Full marker summaries for every PCA cluster. Calibrate against all remaining positions."""

from pathlib import Path
import time, csv, traceback, multiprocessing as mp
import numpy as np, scipy.sparse as sp

H = Path(__file__).resolve().parent


def work(k):
    try:
        p = H / "sections" / k
        d = H / "data" / k
        n = int(__import__("json").loads((p / "meta.json").read_text())["n"])
        genes = np.load(p / "genes.npy")
        with np.load(d / "linked.npz") as z:
            cl = z["cluster"]
            axis = z["axis"]
            pc = z["pc"]
            nx = len(z["columns"])
        assert np.isfinite(pc).all() and n == len(pc) == len(cl)
        X = sp.csc_matrix(
            tuple(np.load(p / (q + ".npy"), mmap_mode="r") for q in ["data", "ind", "ptr"]),
            shape=(n, len(genes)),
        )
        with np.load(p / "map.npz") as z:
            depth = z["depth"]
        belong = sp.csc_matrix(
            (np.ones(n, "f"), cl, np.arange(n + 1, dtype="i4")), shape=(int(cl.max()) + 1, n)
        )
        cnt = np.bincount(cl)
        assert cnt.min() > 0
        out = np.zeros((len(cnt), len(genes), 2), "f")
        for j in range(0, len(genes), 384):
            A = X[:, j : j + 384].tocsr()
            A.data = np.log1p(A.data * (10000.0 / np.repeat(depth, np.diff(A.indptr))))
            out[:, j : j + 384, 0] = (belong @ A).toarray()
            A.data[:] = 1.0
            out[:, j : j + 384, 1] = (belong @ A).toarray()
        assert np.array_equal(out[:, :, 1].sum(0), np.diff(X.indptr))
        assert np.isfinite(out).all()
        np.savez_compressed(d / "summary_build.npz", stats=out, counts=cnt)
        (d / "summary_build.npz").replace(d / "cluster.npz")
        print(
            k,
            n,
            nx,
            len(cnt),
            len(genes),
            int((np.diff(X.indptr) > 0).sum()) * len(cnt),
            *np.round(axis[:2], 6),
            flush=True,
        )
    except Exception:
        traceback.print_exc()
        print("FAILED", k, flush=True)


if __name__ == "__main__":
    pending = {
        r["id"]
        for r in csv.DictReader((H / "coverage.tsv").open(), delimiter="\t")
        if not (H / "data" / r["id"] / "cluster.npz").exists()
    }
    end = time.time() + 320
    with mp.get_context("fork").Pool(3) as pool:
        while pending and time.time() < end:
            current = [k for k in pending if (H / "data" / k / "linked.npz").exists()]
            if current:
                pool.map(work, current, chunksize=1)
            else:
                time.sleep(1)
            pending -= set(current)
    print("Pending", sorted(pending), flush=True)
