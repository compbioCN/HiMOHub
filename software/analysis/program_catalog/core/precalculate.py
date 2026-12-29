from pathlib import Path
import os, numpy as np, pandas as pd, scipy.sparse as sp, h5py, json, multiprocessing as mp, time

p = Path("../program_discovery/discovery/population")
d = Path("../program_families/atlas/cells")
out = Path("portal/explorer")
out.mkdir(exist_ok=True)
Path("cache").mkdir(exist_ok=True)
cat = json.load(open(p / "categories.json"))


def read(x):
    return np.load(p / (x + ".npy"), mmap_mode="r")


rows = read("archive_row")
assert len(rows) == 23031807 and np.array_equal(
    rows, np.load("../reference_atlas/release/analysis_rows.npy", mmap_mode="r")
)
meas = sp.load_npz(d / "measured.npz").tocsr().astype("f")
g = meas.shape[1]
assert meas.max() == 1
projects = read("project").astype("i") * 100 + read("lineage")
clusters = read("cluster").astype("i") + 30000


def run(row):
    i, a, b, _, _, path = row
    dst = Path("cache") / f"{i:03d}.npz"
    if dst.exists():
        return
    keys, iv, n = np.unique(
        np.r_[projects[a:b], clusters[a:b]], return_inverse=True, return_counts=True
    )
    G = sp.csr_matrix(
        (np.ones(len(iv), dtype="f"), (iv, np.tile(np.arange(b - a), 2))), shape=(len(keys), b - a)
    )
    with h5py.File(d / path) as h:
        assert np.array_equal(h["archive_row"][:], rows[a:b])
        mid = h["measurement_id"][:]
        assert mid.max() < meas.shape[0] and mid.min() >= 0
        U = sp.csr_matrix(
            (np.ones(b - a, dtype="f"), (np.arange(b - a), mid)), shape=(b - a, meas.shape[0])
        )
        den = ((G @ U) @ meas).toarray().astype("i")
        X = sp.csr_matrix((h["data"][:], h["indices"][:], h["indptr"][:]), shape=(b - a, g))
        X.sum_duplicates()
        X.eliminate_zeros()
        S = (G @ X).toarray()
        X.data[:] = 1
        det = (G @ X).toarray().astype("i")
        if (det > den).any():
            print("mismatch", i, (det > den).sum(), flush=True)
            raise ValueError
    np.savez(str(dst) + ".tmp.npz", keys=keys, n=n, S=S, det=det, den=den)
    os.replace(str(dst) + ".tmp.npz", dst)


idx = pd.read_csv(d / "index.tsv", sep="\t")
if __name__ == "__main__":
    with mp.get_context("fork").Pool(10) as pool:
        for k, _ in enumerate(pool.imap_unordered(run, idx.itertuples(index=False, name=None))):
            if k % 10 == 0:
                print(time.ctime(), k, len(idx), flush=True)
    keys = np.unique(np.r_[projects, clusters])
    m = len(keys)
    S = np.zeros((m, g))
    den = np.zeros_like(S, dtype="i")
    det = den.copy()
    n = np.zeros(m, dtype="i")
    for i in idx.shard:
        with np.load("cache/%03d.npz" % i) as h:
            u = np.searchsorted(keys, h["keys"])
            S[u] += h["S"]
            den[u] += h["den"]
            det[u] += h["det"]
            n[u] += h["n"]
    assert n.sum() == len(rows) * 2 and not np.any(det > den) and not np.any(den > n[:, None])
    df = pd.DataFrame(
        [
            (
                (cat["project"][x // 100], cat["lineage"][x % 100], "")
                if x < 30000
                else ("", "", cat["cluster"][x - 30000])
            )
            for x in keys
        ],
        columns=["project", "lineage", "cluster"],
    )
    df["profiles"] = n
    df.to_csv(out / "groups.tsv", sep="\t", index=False)
    for name, arr in [
        ("mean", np.divide(S, den, out=S, where=den > 0).astype("f")),
        ("detected", det),
        ("measured", den),
    ]:
        np.save(out / (name + ".npy"), np.ascontiguousarray(arr.T))
    (out / "genes.tsv").write_bytes((d / "genes.tsv").read_bytes())
    print("final", m, g, n.sum())
