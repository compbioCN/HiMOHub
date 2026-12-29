from base import *
from himofig import LINE
import scipy.sparse as sp

sys.path.insert(0, str(D))
from assemble import arr, frozen, rel

cats = json.loads((frozen / "categories.json").read_text())


def cat(k):
    return np.array(cats[k])


cls = read(E / "release/clusters.tsv")
palette = read(OLD.parent / "reference_atlas/report/Atlas_subtypes_named_key.tsv")


def build():
    ix = arr("archive_row")
    assert len(ix) == 23031807 and np.array_equal(
        ix, np.load(rel / "analysis_rows.npy", mmap_mode="r")
    )
    lineage = arr("lineage")
    cluster = arr("cluster")
    mod = arr("modality")
    keys = sorted(np.unique(cluster))
    assert len(keys) == 258
    ids = np.searchsorted(keys, cluster).astype("i")
    modes = (mod == cats["modality"].index("nucleus")).astype("i")
    names = cat("cluster")[keys]
    z = cls.set_index("cluster").loc[names].reset_index()
    z["color"] = z.lineage.map(LINE)
    z["subcolor"] = z.cluster.map(palette.set_index("cluster").color)
    assert z.subcolor.notna().all()
    z["id"] = np.arange(len(z))
    for me, col in enumerate(["cell", "nucleus"]):
        assert np.array_equal(np.bincount(ids[modes == me], minlength=len(z)), z[col])
    write(z, "clusters.tsv")
    shape = (516, 824 * 824)

    def bin_(xy):
        lo = xy.min(0)
        hi = xy.max(0)
        a = (5 + 813 * (xy - lo) / (hi - lo)).astype("i")
        return a[:, 0] + (823 - a[:, 1]) * 824

    for k in ["X_umap", "X_umap_within"]:
        xy = arr(k)
        assert np.isfinite(xy).all()
        if k == "X_umap":
            v = bin_(xy)
        else:
            v = np.zeros(len(xy), dtype="i")
            for catid in np.unique(lineage):
                h = lineage == catid
                v[h] = bin_(xy[h])
        m = sp.coo_matrix((np.ones(len(xy), dtype="i"), (ids * 2 + modes, v)), shape=shape).tocsr()
        assert np.all(m.sum(1).A1 == z[["cell", "nucleus"]].values.ravel())
        print(k, m.nnz, flush=True)
        sp.save_npz(R / (k + ".npz"), m)


if __name__ == "__main__":
    build()
