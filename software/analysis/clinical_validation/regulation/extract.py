from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp

W = Path(__file__).resolve().parents[1]
R = W.parent
V = R / "program_catalog/phenotype"
D = R / "program_discovery/discovery"
m = pd.read_table(D / "units.tsv.gz", dtype={"dx": str, "donor": str})
print(m.columns[:20], flush=True)
l = pd.read_table(R / "regulatory_evidence/regulatory/strict_replication.tsv")
g = pd.read_table(R / "reference_atlas/core/genes.tsv").gene.to_numpy()
wanted = sorted(
    set(l.gene)
    | {
        "CXCL8",
        "CXCL9",
        "CXCL10",
        "S100A12",
        "IL1B",
        "S100A8",
        "S100A9",
        "VCAN",
        "CD14",
        "PTPRC",
        "CD68",
        "TREM2",
        "HLA-DRA",
        "GZMB",
        "FCGR3B",
        "LYZ",
    }
)
res = []
for p in ["0e5c75_blood", "0e5c75_ileum", "5e9d99_ileum", "5e9d99_blood"]:
    if not (D / "counts" / (p + ".npz")).exists():
        continue
    y = m[
        (m.p == p)
        & (m.dx == "02.01")
        & m.cluster.isin(["T", "B", "MonoMac", "Plasma", "Epithelial", "Total"])
        & (m.dn >= 20)
        & (m.depth >= 10000)
    ].copy()
    if not len(y):
        continue
    names = pd.Index(g[np.load(D / "counts" / (p + ".genes.npy"))])
    A = sp.load_npz(D / "counts" / (p + ".npz")).tocsr()[y.id.astype(int).values]
    assert np.allclose(A.sum(1).A1, y.depth)
    cols = names.intersection(wanted)
    r = np.log2(1 + 1e6 * A[:, names.get_indexer(cols)].toarray() / y.depth.to_numpy()[:, None])
    z = pd.concat([y, pd.DataFrame(r, index=y.index, columns=cols)], axis=1)
    print(p, len(y), z.inflammation.value_counts().to_dict(), len(cols), flush=True)
    res.append(z)
k = pd.concat(res)
pd.to_pickle(k, W / "regulation/input.pkl")
