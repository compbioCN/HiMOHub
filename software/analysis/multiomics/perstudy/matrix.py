"""Read submitted count / log-expression files under the reference atlas row mask. Store per-unit CSC for gene queries."""

import numpy as np, pandas as pd, scipy.sparse as sp
import os, sys, ctypes as ct, json, time, traceback, multiprocessing as mp
from pathlib import Path

H = Path(__file__).resolve().parent
os.chdir(H)
D = H.parents[1] / "reference_atlas"
u = pd.read_table("units.tsv", dtype={"unit": str})
g = Path("genes.txt").read_text().splitlines()
c = np.load("cover.npy", mmap_mode="r")
a = np.load(D / "release/analysis_rows.npy", mmap_mode="r")


def addr(v):
    return ct.c_void_p(v.ctypes.data)


lib = ct.CDLL(str(D / "scripts/measure.so"))


def work(row):
    row = rows[row]
    i = row.Index
    out = Path("data") / str(row.id) / str(i)
    out.mkdir(exist_ok=True)
    if (out / "stats.npz").is_file():
        return i, 0
    try:
        S = D / "core/units" / row.unit
        cols = np.load(S / "genes.npy")
        ix = np.load(S / "final.npy")[a[row.a : row.b] - row.start]
        assert len(ix) == row.keep
        if not len(ix):
            return i, 0
        X = sp.load_npz(D / row.matrix).tocsr()[ix]
        assert len(cols) == X.shape[1]
        X.data = X.data.astype("f", copy=False)
        ptr = X.indptr.astype("i8", copy=False)
        if row.scale == "lognorm":
            np.expm1(X.data, out=X.data)
        else:
            assert row.scale == "counts", row.scale
        B = np.zeros((len(ix), 4))
        B[:, 0] = np.ravel(X.sum(axis=1))
        lib.norm(len(ix), addr(ptr), addr(X.data), addr(B), 0)
        C = sp.csr_matrix(
            (np.ones(np.sum(cols >= 0), "f"), (np.where(cols >= 0)[0], cols[cols >= 0])),
            shape=(len(cols), len(g)),
        )
        Y = (X @ C).tocsc()
        del X
        Y.sum_duplicates()
        Y.eliminate_zeros()
        assert Y.nnz and Y.has_sorted_indices and np.isfinite(Y.data).all() and (Y.data > 0).all()
        n = np.diff(Y.indptr)
        assert (c[i] | (n == 0)).all()
        np.save(out / "ptr", Y.indptr)
        np.save(out / "row", Y.indices)
        np.save(out / "value", Y.data)
        Y.data = Y.data.astype("d")
        s = Y.sum(0).A1
        np.square(Y.data, out=Y.data)
        q = Y.sum(0).A1
        np.savez(out / "st.npz", n=n, s=s, q=q)
        os.replace(out / "st.npz", out / "stats.npz")
        return i, Y.nnz
    except Exception:
        traceback.print_exc()
        return i, -1


if __name__ == "__main__":
    # Process complete projects in size order. Prevent the few largest cohorts from delaying downstream jobs.
    jobs = [
        r
        for id_, df in sorted(list(u.groupby("id")), key=lambda q: -q[1].keep.sum())
        for r in df.itertuples()
        if r.keep
    ]
    rows = {r.Index: r for r in jobs}
    todo = list(rows)
    print("start", time.ctime(), len(todo))
    errors = []
    total = 0
    with mp.get_context("fork").Pool(int(sys.argv[1]), maxtasksperchild=30) as pool:
        for n, (i, v) in enumerate(pool.imap_unordered(work, todo)):
            if v < 0:
                errors.append(i)
            total += max(0, int(v))
            if n % 30 == 0:
                print(n, i, total, len(errors), time.ctime(), flush=True)
    print("end", time.ctime(), total, errors)
