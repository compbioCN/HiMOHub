from assemble import *

folder = d / "selected"
out = d / "counts"
out.mkdir(exist_ok=True)


def do(m):
    u, v = m
    sub = a.loc[a.source.eq(u) & a.region.eq(v)].copy()
    sub["dn"] = sub["n"]
    sub["dm"] = sub["mapped"]
    broad = sub.copy()
    broad["cluster"] = broad.lineage
    broad2 = sub.copy()
    broad2["cluster"] = "Total"
    broad2["lineage"] = "Total"
    sb = pd.concat([sub, broad, broad2])
    g = sb.groupby(["sid", "lineage", "cluster"], sort=False)
    tab = g[["dn", "dm"]].sum().reset_index()
    tab["p"] = name(m)
    tab["id"] = np.arange(len(tab))
    splits = []
    loc = []
    for unit, ss in sub.groupby("unit", sort=False):
        splits.append(read_csr(folder / (unit + ".npz"))[ss.urow.to_numpy()])
        loc.extend(ss.index)
    X = sp.vstack(splits, format="csr")
    L = sub.index.get_indexer(loc)
    n = len(sub)
    im = g.ngroup().values.reshape(3, n)[:, L].ravel()
    H = sp.csr_matrix(
        (np.ones(len(im), dtype="int32"), (im, np.tile(np.arange(n), 3))), shape=(len(tab), n)
    )
    Y = H @ X
    assert np.array_equal(Y.sum(1).A1, tab.dm)
    keep = np.asarray(measured[sub.measurement_id.unique()].mean(0)).ravel() > 0.999999
    np.save(out / (name(m) + ".genes.npy"), np.where(keep)[0])
    Y = Y[:, keep]
    Y.sort_indices()
    tab["depth"] = Y.sum(1).A1
    sp.save_npz(out / (name(m) + ".npz"), Y, compressed=False)
    return tab


def name(m):
    return m[0] + "_" + m[1].replace(" ", "_")


if __name__ == "__main__":
    a = pd.read_csv("selected.tsv", sep="\t")
    a["urow"] = a.groupby("unit").cumcount()
    x = read("specimens.tsv")
    x.sid = x.sid.astype(int)
    a = a.merge(x[["sid", "source", "region"]], on="sid")
    measured = sp.load_npz(rel / "measured_genes.npz").tocsr().astype(bool)
    sets = a.groupby(["source", "region"]).size().sort_values(ascending=False).index
    with get_context("fork").Pool(10) as pool:
        tab = pd.concat(pool.map(do, sets, chunksize=1), ignore_index=True)
    tab = tab.merge(x, on="sid", validate="m:1")
    assert (tab[tab.cluster == "Total"].dn == tab[tab.cluster == "Total"].n.astype(int)).all()
    tab.to_csv("units.tsv.gz", sep="\t", index=False)
    print(len(tab), tab.cluster.nunique(), tab.loc[tab.cluster.eq("Total"), "dn"].sum())
