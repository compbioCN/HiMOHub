import numpy as np, pandas as pd
from pathlib import Path
from scipy import sparse as sp

H = Path(__file__).resolve().parent
C = H.parent
D = C.parent / "differential"
G = C.parents[1] / "program_discovery" / "discovery"


def load(p):
    return pd.read_table(p, keep_default_na=False, low_memory=False)


network = load(C / "dorothea_hs.tsv")
M = (
    network[
        (network.tf == "STAT1") & network.confidence.isin(["A", "B"]) & network.target.ne("STAT1")
    ]
    .set_index("target")
    .mor.to_dict()
)
glist = load(C.parents[1] / "reference_atlas/core/genes.tsv").gene


def activity(G, y, case):
    lib = y.sum(1)
    assert np.all(lib > 0)
    keep = ((y >= 2) & (y * 1.0e6 >= lib[:, None])).sum(0) >= max(
        3, int(0.5 * min(case.sum(), (1 - case).sum()))
    )
    z = np.log2(1 + y[:, keep] * 1.0e6 / lib[:, None])
    z -= z.mean(0)
    z /= np.sqrt(z.var(0, ddof=1) + 0.25)
    w = np.asarray([M.get(k, 0) for k in G[keep]])
    assert np.count_nonzero(w) >= 0.15 * len(M)
    rho = np.corrcoef(w, z)[0, 1:]
    return rho * np.sqrt((len(w) - 2) / (1 - rho * rho))


def independent(c, ids, x, is_discovery, case, scores):
    if is_discovery:
        p = G / "models" / (c + "__T")
        col = load(str(p) + ".gene").gene.values
        y = np.fromfile(str(p) + ".bin", dtype="<i4").reshape(-1, len(col))
        mat = sp.load_npz(G / "counts" / (c.rsplit("__", 1)[0] + ".npz")).tocsr()
        assert np.array_equal(mat[ids.id.astype(int).values].toarray(), y)
        sub = x[x.cluster.isin(["T.09", "T.13"]) & x.sid.isin(ids.sid)]
        rix = ids.set_index("sid").index.get_indexer(sub.sid)
        rest = y.copy()
        np.subtract.at(rest, rix, mat[sub.id.astype(int).values].toarray())
    else:
        p = D / "matrices" / c
        col = load(p / "genes.tsv").gene.values
        y = np.fromfile(p / "T.bin", dtype="<i4").reshape(-1, len(col))
        rest = y.copy()
        colidx = pd.Index(glist).get_indexer(col)
        assert colidx.min() >= 0
        sub = x[x.cluster.isin(["T.09", "T.13"]) & x.sid.isin(ids.sid)]
        for unit, h in sub.groupby("unit"):
            mat = sp.load_npz(G / "pseudobulk" / (unit + ".npz")).tocsr()
            rix = ids.set_index("sid").index.get_indexer(h.sid)
            np.subtract.at(rest, rix, mat[h.unit_row.values.astype(int)][:, colidx].toarray())
    assert np.all(rest >= 0)
    assert np.allclose(activity(col, y, case), scores)
    return activity(col, rest, case)
