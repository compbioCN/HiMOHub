from expression import *
import anndata as ad

q = catalog()
release = dest / "HiMOHub.h5ad"
df = pd.read_csv(dest / "units.tsv", sep="\t", dtype={"unit": str})
blocks = list(read(dest / "expression_blocks.tsv"))
assert len(blocks) == 180
assert set(df.unit) == {c["unit"] for c in q}
assert (df.stop - df.start == df.n).all()
N = int(df.n.sum())
h = {}
with h5py.File(release, "r") as f:
    x = f["X"]
    N2, m = x.attrs["shape"]
    assert N2 == N and m == len(sid)
    assert np.all((np.diff(x["indptr"][:]) > 0))
    assert x["data"].is_virtual
    for rec in blocks:
        p = dest / rec["file"]
        assert p.stat().st_size == int(rec["bytes"])
        with h5py.File(p) as t:
            for k in ["data", "indices"]:
                for i in [0, len(t[k]) // 2, len(t[k]) - 25]:
                    a = int(rec["offset"]) + i
                    assert np.array_equal(t[k][i : i + 25], x[k][a : a + 25]), (p, i)
    h["virtual_blocks"] = len(blocks)
    h["nonzeros"] = len(x["indices"])
    for col, expected in [
        ("cluster", "clusters/cluster_summary.tsv"),
        ("lineage", "clusters/lineage_summary.tsv"),
    ]:
        tab = {a[col]: int(a["n"]) for a in read(expected)}
        v = dict(
            zip(
                f["obs/" + col + "/categories"].asstr()[:],
                np.bincount(f["obs/" + col + "/codes"][:]),
            )
        )
        assert {a: n for a, n in v.items() if n} == tab
    h["row_count"] = N
    h["gene_count"] = len(sid)
    h["source_units"] = len(q)
    print("h5py verified", h, time.ctime(), flush=True)


def check(x):
    c = q[x]
    u = c["unit"]
    r = cache(u)
    X = loadx(Path(c["path"]))
    t = np.load(r / "final.npy")
    p = np.unique([0, len(t) // 2, len(t) - 1])
    y = limit(norm(X[t[p]], int(c["scale"])), np.load(r / "genes.npy"), len(sid))
    with h5py.File(release, "r") as f:
        g = f["X"]
        for j, i in enumerate(p):
            ix = int(df.start.iloc[x]) + int(i)
            a, b = g["indptr"][ix : ix + 2]
            assert (g["indices"][a:b] == y[j].indices).all() and np.allclose(
                g["data"][a:b], y[j].data, atol=3e-5
            )
            assert f["obs/source_index"][ix] == t[i]
    return len(p)


checkids = set(np.linspace(0, len(q) - 1, 40, dtype=int))
checkids.update(
    [next(i for i, c in enumerate(q) if c["source"] == s) for s in set(c["source"] for c in q)]
)
with mp.get_context("fork").Pool(10) as t:
    h["matched_source_rows"] = sum(t.map(check, sorted(checkids)))
print("source verified", time.ctime(), flush=True)
a = ad.read_h5ad(release, backed="r")
assert a.shape == (N, len(sid))
assert np.isfinite(a.obsm["X_umap"]).all()
assert (np.array(a.var_names) == symbols).all()
for i in [0, 195234, 15402561, N - 2]:
    x = a.X[i : i + 2]
    assert x.nnz > 0 and np.isfinite(x.data).all() and (x.indices >= 0).all()
h["backed_read"] = True
h["file_size_bytes"] = release.stat().st_size + sum(int(x["bytes"]) for x in blocks)
print(a.shape, list(a.obs_names[:2]), a.obs_names[-1], time.ctime())
a.file.close()
(dest / "verified.json").write_text(json.dumps(h, indent=2))
