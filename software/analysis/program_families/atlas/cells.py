from lib import *

sys.path.insert(0, str(rel))
from open_atlas import check_files
from scipy.sparse import csr_matrix
from multiprocessing import get_context

check_files()
base = P / "cells"
base.mkdir(exist_ok=True)
b = df(rel / "expression_blocks.tsv")
z = np.r_[0, np.cumsum(b.rows)]
assert z[-1] == 27327813
j0 = np.searchsorted(ix, z)
catalogue = [(r.key, r.genes, "IsDiscovery") for r in df(prev / "sets.tsv").head(7).itertuples()] + [
    (r.program, r.top30, "CohortInventory")
    for r in df(root / "cohort_inventory/atlas/programs.tsv").itertuples()
]
qc = {
    "T": "CD3D CD3E TRAC TRBC2",
    "B": "MS4A1 CD79A CD79B CD19",
    "Plasma": "MZB1 JCHAIN SDC1 TNFRSF17",
    "MonoMac": "C1QA C1QB CD14 LST1 FCGR3A",
    "Epithelial": "KRT8 KRT18 KRT19 EPCAM KRT14",
    "Fibroblast": "COL1A1 COL1A2 DCN COL3A1",
    "Endothelial": "PECAM1 VWF KDR EMCN",
    "Neuron": "SNAP25 SYT1 RBFOX3 SLC17A7",
    "Astrocyte": "AQP4 GFAP SLC1A2 ALDH1L1",
    "Oligodendrocyte": "MOG MBP PLP1 MAG",
    "Microglia": "P2RY12 TMEM119 CSF1R CX3CR1",
    "Erythroid": "HBA1 HBA2 HBB AHSP",
}
catalogue += [("QC_" + k, "|".join(v.split()), "QC") for k, v in qc.items()]
lists = [set(v.split("|")) for _, v, _ in catalogue]
matw = sp.csr_matrix(np.array([[float(g in s) for s in lists] for g in genes], np.float32))
cov = (measured.astype("f") @ matw).toarray()
nfeat = np.array(list(map(len, lists)))
umap = pd.Index(units.unit).get_indexer(cat("unit"))[arr("unit")]
assert umap.min() >= 0


def work(i):
    f = base / f"{i:03d}.h5"
    a, b1 = j0[i : i + 2]
    n = b1 - a
    if not n:
        return [i, a, b1, 0, 0, ""]
    if f.is_file():
        with h5py.File(f) as h:
            assert h["scores"].shape == (n, len(lists))
            return [i, a, b1, n, len(h["data"]), f.name]
    sl = ix[a:b1] - z[i]
    with h5py.File(rel / b.file.iloc[i]) as h:
        ptr = h["indptr"][:].astype(np.int64)
        ptr -= ptr[0]
        assert ptr[-1] == len(h["data"])
        t = csr_matrix((h["data"][:], h["indices"][:], ptr), shape=(len(ptr) - 1, len(genes)))[sl]
    assert np.isfinite(t.data).all() and t.data.min() >= 0
    co = cov[umap[a:b1]]
    scores = (t @ matw).toarray() / np.maximum(co, 1)
    scores[co < nfeat[None] * 0.8] = np.nan
    tmp = base / f"{i:03d}.tmp"
    with h5py.File(tmp, "w") as h:
        for k, ar in [
            ("indptr", t.indptr),
            ("indices", t.indices),
            ("data", t.data),
            ("scores", scores),
            ("archive_row", ix[a:b1]),
            ("measurement_id", umap[a:b1]),
        ]:
            h.create_dataset(k, data=ar, compression="lzf", shuffle=True)
        h.attrs["shape"] = t.shape
        h.attrs["offset"] = int(a)
    os.replace(tmp, f)
    return [i, a, b1, n, t.nnz, f.name]


if __name__ == "__main__":
    write(pd.DataFrame(catalogue, columns=["program", "genes", "type"]), base / "programs.tsv")
    write(dict(gene=genes), base / "genes.tsv")
    np.save(base / "coverage", cov)
    sp.save_npz(base / "measured.npz", measured)
    np.save(base / "loadings", matw.toarray())
    with get_context("fork").Pool(16) as pool:
        r = []
        for v in pool.imap_unordered(work, range(len(b))):
            r.append(v)
            if len(r) % 10 == 0:
                print(len(r), sum(t[3] for t in r), flush=True)
    tab = pd.DataFrame(r, columns="shard start stop profiles nnz path".split()).sort_values("shard")
    assert tab.profiles.sum() == len(ix)
    write(tab, base / "index.tsv")
    print(tab.profiles.sum(), tab.nnz.sum())
