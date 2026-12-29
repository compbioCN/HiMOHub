"""Aggregate masked means, preserving measured zeros and the frozen roster."""

from pathlib import Path
import numpy as np, pandas as pd, json
from scipy import sparse as sp, stats

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
P = D / "private"
O = D / "public"
C = R / "program_families/atlas/cells"
A = R / "program_discovery/discovery/population"


def read(f, **kw):
    return pd.read_table(f, keep_default_na=False, **kw)


def save(x, name):
    x = pd.DataFrame(x)
    x.to_csv(O / f"Source27_{name}.tsv", sep="\t", index=False, float_format="%.10g")
    return x


book = read(W / "landscape/catalog.tsv").set_index("signature")
fam = read(C / "families.tsv")
assert (book.loc[fam.family].genes.values == fam.genes.values).all()
names = book.loc[fam.family].short.to_list()
cat = read(W / "design/public/clusters.tsv").set_index("cluster")


def meta():
    u = read(C.parent / "foundation/all_sample_strata.tsv.gz", dtype=str)
    k = read(R / "multiomics/overview/tissue_key.tsv")
    u["tissue27"] = u.tissue.map(k.set_index("tissue").site14.to_dict())
    assert u.tissue27.notna().all()
    u["uid"] = u.uid.astype(int)
    u["n"] = u.n.astype(int)
    return u


def run():
    import h5py
    from concurrent.futures import ThreadPoolExecutor

    sel = np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
    assert len(sel) == 23031807 and np.array_equal(
        sel, np.load(A / "archive_row.npy", mmap_mode="r")
    )
    u = meta()
    keys = list(u.columns[1:15])
    vocab = json.loads((A / "categories.json").read_text())
    lookup = pd.DataFrame({g: pd.Index(vocab[g]).get_indexer(u[g]) for g in keys})
    assert (lookup.values >= 0).all() and not lookup.duplicated().any()
    lookup["uid"] = u.uid
    ar = {g: np.load(A / (g + ".npy"), mmap_mode="r") for g in keys + ["cluster"]}
    cl = pd.Index(cat.index).get_indexer(vocab["cluster"])

    def task(r):
        sl = slice(r.start, r.stop)
        n = r.profiles
        with h5py.File(C / r.path) as h:
            assert np.array_equal(h["archive_row"][:], sel[sl])
        y = np.load(C / f"{r.shard:03d}.family.npy", mmap_mode="r")
        assert y.shape == (n, 85)
        c = cl[ar["cluster"][sl]]
        assert c.min() >= 0
        m = pd.DataFrame({k: v[sl] for k, v in ar.items()})
        g = m.groupby(keys + ["cluster"], sort=False).ngroup().to_numpy()
        t = m.loc[~m.duplicated()].merge(lookup, on=keys, how="left", sort=False, validate="m:1")
        assert t.uid.notna().all()
        k = t.uid.values * 258 + cl[t.cluster.values]
        summ = sp.csr_matrix((np.ones(n), (g, np.arange(n))))
        return k, np.bincount(g), summ @ np.nan_to_num(y), summ @ np.isfinite(y).astype("f")

    idx = read(C / "index.tsv").query("profiles>0")
    with ThreadPoolExecutor(6) as pool:
        r = list(pool.map(task, idx.itertuples()))
    k, n, x, z = [np.concatenate(v) for v in zip(*r)]
    key, inv = np.unique(k, return_inverse=True)
    a = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))))
    n = (a @ n).astype(int)
    x = a @ x
    z = a @ z
    assert n.sum() == 23031807 and np.array_equal(np.bincount(key // 258, weights=n), u.n)
    assert np.array_equal(np.bincount(key % 258, weights=n), cat.profiles)
    assert ((z == 0) | (z == n[:, None])).all()
    a = sp.csr_matrix((np.ones(len(key)), (key % 258, np.arange(len(key)))))
    prev = read(C.parent / "cluster_coverage.tsv", index_col=0).loc[cat.index, fam.family]
    np.testing.assert_array_equal(a @ z, prev)
    x[z == 0] = np.nan
    m = u.iloc[key // 258].reset_index(drop=True).copy()
    m["cluster"] = cat.index[key % 258]
    m["lineage"] = cat.lineage.values[key % 258]
    m["count"] = n
    pd.to_pickle((m, x), P / "scores.pkl")
    print(len(m), len(u), np.nansum(x), n.sum())


if __name__ == "__main__":
    run()
