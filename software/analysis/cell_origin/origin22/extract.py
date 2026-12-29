"""Sum raw counts and per-profile normalized expression for named clusters in the reference atlas mask."""

import numpy as np, pandas as pd, scipy.sparse as sp, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

D = Path(__file__).resolve().parent
Q = D / "private"
O = D / "public"
R = D.parents[1]
S = R / "reference_atlas"
V = R / "tissue_niches"
P = V / "perstudy"
genesets = {
    "Effector": "GZMA GZMB GZMH PRF1 GNLY CCL5",
    "Residency": "ITGAE CD69 CXCR6 ZNF683 ITGA1",
    "IFN": "IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1",
    "IgG": "IGHG1 IGHG2 IGHG3 IGHG4",
    "IgA": "IGHA1 IGHA2",
    "Inflammatory": "IL6 CXCL1 CCL2 IL11 MMP3 CXCL8",
    "Infiltrate": "S100A8 S100A9 S100A12 IL1B FCN1 VCAN",
    "Chemokine": "CXCL9 CXCL10",
    "Injury": "IL4I1 IDO1 CCL22 VMO1 MMP1 LYZ",
    "Barrier": "LCN2 DUOX2 DUOXA2 IFI27",
    "Repair": "MUC2 TFF3 KRT20",
    "T17": "IL17A IL17F IL23R CCL20 IL22",
}
genesets = {k: g.split() for k, g in genesets.items()}


def export(t, n):
    t.to_csv(O / ("Cell_" + n + ".tsv"), float_format="%.10g", sep="\t", index=False)
    return t


def run(code):
    ref = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    ids = pd.read_table(P / "units.tsv")
    ids = ids[(ids.project == "GEO/GSE" + code) & (ids.keep > 0)].copy()
    assert ids.id.nunique() == 1 and ids.scale.eq("counts").all()
    category = json.loads((P / "categories.json").read_text())
    ann = pd.read_table(V / "design/public/clusters.tsv").set_index("cluster")
    cell = np.load(P / "data" / str(ids.id.iat[0]) / "cell.npz")
    rows = np.concatenate([ref[a:b] for a, b in zip(ids.a, ids.b)])
    assert np.array_equal(cell["row"], rows) and np.array_equal(
        cell["unit"], np.repeat(ids.index, ids.keep)
    )
    c = cell["cluster"]
    assert np.min(c) >= 0 and len(c) == ids.keep.sum()
    rn = (P / "genes.txt").read_text().splitlines()
    panel = sorted({g for a in genesets.values() for g in a})
    ix = np.array([rn.index(g) for g in panel])
    assert np.load(P / "cover.npy", mmap_mode="r")[np.ix_(ids.index, ix)].all()

    def worker(r):
        unit = S / "core/units" / r.unit
        assert r.a == np.searchsorted(ref, r.start) and r.b == np.searchsorted(ref, r.stop)
        sl = np.load(unit / "final.npy")[ref[r.a : r.b] - r.start]
        x = sp.load_npz(S / r.matrix).tocsr()[sl]
        assert x.shape[0] == r.keep
        assert (x.data >= 0).all() and (x.data == np.floor(x.data)).all()
        mp = np.load(unit / "genes.npy")
        i, j = np.where(mp[:, None] == ix)
        y = x @ sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(x.shape[1], len(ix)))
        depth = x.sum(1, dtype="int64").A1
        assert (depth > 0).all()
        cl, lab, n = np.unique(
            c[r.local : r.local + r.keep], return_counts=True, return_inverse=True
        )
        group = sp.csr_matrix(
            (np.ones(len(lab)), (lab, np.arange(len(lab)))), shape=(len(cl), len(lab))
        )
        h = pd.DataFrame((group @ y).toarray(), columns=panel)
        z = pd.DataFrame(
            (group @ y.multiply((1e4 / depth)[:, None])).toarray(),
            columns=["n_" + g for g in panel],
        )
        v = pd.DataFrame(
            {
                "unit": r.Index,
                "cluster": np.array(category["cluster"])[cl],
                "cells": n,
                "depth": group @ depth,
            }
        )
        return pd.concat([v, h, z], axis=1)

    with ThreadPoolExecutor(5) as pool:
        out = pd.concat(list(pool.map(worker, ids.itertuples())), ignore_index=True)
    out = out.join(ann[["lineage", "name"]], on="cluster", validate="m:1")
    assert out.lineage.notna().all() and len(out) == len(out.drop_duplicates(["cluster", "unit"]))
    if code == "282122":
        orig = pd.read_pickle(V / "expression/private/linear.pkl")
        keep = ["unit", "cluster", "cells"]
        out = out.merge(
            orig[keep + ["donor", "site", "diagnosis", "arm", "treatment", "inflammation"]],
            on=keep,
            validate="1:1",
        )
        assert len(out) == len(orig)
        raw, dep = pd.read_pickle(V / "phenotype/private/sum_counts.pkl")
        z = out.groupby("unit")[panel + ["depth"]].sum()
        np.testing.assert_array_equal(z.depth, dep.loc[z.index])
        np.testing.assert_array_equal(z[panel], raw.loc[z.index, panel])
        check = orig.set_index(keep).sort_index()
        t = out.set_index(keep).sort_index()
        for g in set(panel) & set(orig):
            np.testing.assert_allclose(t["n_" + g], check[g], atol=0.0001, rtol=0.00005)
    print(code, out.shape, out.cells.sum(), out.depth.sum(), flush=True)
    out.to_pickle(Q / (code + ".pkl"))


if __name__ == "__main__":
    import sys

    for code in sys.argv[1:]:
        run(code)
