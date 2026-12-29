"""Revisit component genes on a linear UMI scale from the named cluster pseudobulks."""

from atlas import *
from concurrent.futures import ThreadPoolExecutor

G = [
    "Epithelial stress",
    "S100 response",
    "Chitinases",
    "VEGFA / AREG",
    "IFN response",
    "OSM / HBEGF",
]


def family(g):
    return book.loc[book.short == g, "genes"].iat[0].split("|")


pair = ["S100A8", "S100A9"]


def run():
    L = R / "HiMOHub_step9/discovery"
    sel = np.load(R / "HiMOHub_step8/release/analysis_rows.npy")
    assert len(sel) == 23031807 and np.array_equal(
        sel, np.load(A / "archive_row.npy", mmap_mode="r")
    )
    r = read(L / "strata.tsv.gz", dtype={"unit": str, "donor": str})
    assert r.n.sum() == len(sel)
    assert np.array_equal(r.groupby("cluster").n.sum().reindex(cat.index), cat.profiles)
    k = read(R / "HiMOHub_step14/overview/tissue_key.tsv")
    r["organ"] = r.tissue.map(k.set_index("tissue").site14.to_dict()).replace(
        dict.fromkeys(["Intestine", "Small bowel", "Ileum", "Colon", "Rectum", "Duodenum"], "Gut")
    )
    h = r[
        (r.scale == "counts")
        & (r.modality == "cell")
        & r.organ.isin(["Skin", "Gut", "Lung", "Gingiva", "Nose", "Airway"])
    ].copy()
    h = h.reset_index(drop=True)
    genes = list(
        dict.fromkeys(
            sum([family(k) for k in G], [])
            + ["LCN2", "KRT14", "KRT1", "FCER1G", "LYZ", "C1QB", "KRT8", "EPCAM", "KRT10"]
        )
    )
    ix = pd.Index(read(R / "HiMOHub_step8/core/genes.tsv").gene).get_indexer(genes)
    assert ix.min() >= 0
    cov = (
        sp.load_npz(R / "HiMOHub_step8/release/measured_genes.npz")
        .tocsr()[:, ix]
        .toarray()
        .astype(bool)
    )

    def one(z):
        u, t = z
        x = sp.load_npz(L / "pseudobulk" / (u + ".npz")).tocsr()
        y = x[t.unit_row.values]
        np.testing.assert_allclose(y.sum(1).A1, t.mapped)
        v = y[:, ix].toarray().astype(float)
        v[~cov[t.measurement_id.values]] = np.nan
        return pd.DataFrame(v, index=t.index, columns=genes)

    with ThreadPoolExecutor(7) as pool:
        ans = pd.concat(list(pool.map(one, h.groupby("unit", sort=False)))).sort_index()
    assert ans.index.equals(h.index)
    pd.to_pickle((h, ans), P / "gene_counts.pkl")
    print(h.n.sum(), h.block.nunique(), len(h), len(ix))


if __name__ == "__main__":
    run()
