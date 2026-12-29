"""Return to individual T cell counts, preserving the exact atlas selection."""

from measure import *

features = genesets["Residency"] + genesets["T17"]


def cells(code):
    ref = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    ids = pd.read_table(P / "units.tsv")
    ids = ids[(ids.project == "GEO/GSE" + code) & (ids.keep > 0)].copy()
    t = pd.read_pickle(Q / (code + ".pkl"))
    t = t[t.lineage == "T"].copy()
    assert ids.id.nunique() == 1 and ids.scale.eq("counts").all()
    clusters = np.array(json.loads((P / "categories.json").read_text())["cluster"])
    cell = np.load(P / "data" / str(ids.id.iat[0]) / "cell.npz")
    rows = np.concatenate([ref[a:b] for a, b in zip(ids.a, ids.b)])
    assert np.array_equal(cell["row"], rows) and np.array_equal(
        cell["unit"], np.repeat(ids.index, ids.keep)
    )
    c = cell["cluster"]
    assert np.min(c) >= 0 and len(c) == ids.keep.sum()
    ix = np.array([(P / "genes.txt").read_text().splitlines().index(g) for g in features])

    def worker(r):
        sub = clusters[c[r.local : r.local + r.keep]]
        mask = np.isin(sub, t.cluster.unique())
        if not mask.any():
            return
        unit = S / "core/units" / r.unit
        sl = np.load(unit / "final.npy")[ref[r.a : r.b][mask] - r.start]
        x = sp.load_npz(S / r.matrix).tocsr()[sl]
        mp = np.load(unit / "genes.npy")
        i, j = np.where(mp[:, None] == ix)
        y = x @ sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(x.shape[1], len(ix)))
        d = pd.DataFrame(y.toarray().astype("int64"), columns=features)
        d["depth"] = x.sum(1, dtype="int64").A1
        d["cluster"] = sub[mask]
        d["unit"] = r.Index
        return d

    with ThreadPoolExecutor(5) as pool:
        out = pd.concat(list(pool.map(worker, ids.itertuples())), ignore_index=True)
    z = out.groupby(["unit", "cluster"])
    h = t.set_index(["unit", "cluster"]).sort_index()
    np.testing.assert_array_equal(z.size(), h.cells)
    np.testing.assert_array_equal(z[features + ["depth"]].sum(), h[features + ["depth"]])
    out.to_pickle(Q / ("T" + code + ".pkl"))
    print(code, len(out), flush=True)


if __name__ == "__main__":
    for c in ["278330", "282122"]:
        cells(c)
