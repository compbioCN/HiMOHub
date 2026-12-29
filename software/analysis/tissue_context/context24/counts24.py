"""Direct subtype counts from the released reference atlas analysis mask."""

from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, json
from concurrent.futures import ThreadPoolExecutor

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
P = W / "perstudy"
S = R / "reference_atlas"
Q = D / "private"
O = D / "public"
cells = {
    "IgG plasma": ("Plasma", "IgG plasma"),
    "IgA plasma": ("Plasma", "IgA plasma"),
    "C1Q Mac": ("MonoMac", "C1QA"),
    "CCR6 T": ("T", "CCR6"),
    "WNT2B Fib": ("Fibroblast", "WNT2B"),
    "IL6 Fib": ("Fibroblast", "IL6[+]"),
    "GZMK T": ("T", "GZMK"),
    "TRDC T": ("T", "TRDC"),
}
groups = ["IgG plasma", "C1Q Mac", "CCR6 T", "WNT2B Fib", "IL6 Fib"]


def save(d, k, adj=None):
    from scipy.stats import false_discovery_control

    d = pd.DataFrame(d)
    if adj is not None:
        valid = d.p.notna()
        if adj:
            d.loc[valid, "q"] = d[valid].groupby(adj).p.transform(false_discovery_control)
        else:
            d.loc[valid, "q"] = false_discovery_control(d.loc[valid, "p"])
    d.to_csv(O / ("Context24_" + k + ".tsv"), index=False, sep="\t", float_format="%.10g")
    return d


def main():
    ref = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    ids = pd.read_table(P / "units.tsv")
    ids = ids[(ids.project == "GEO/GSE282122") & (ids.keep > 0)]
    assert ids.id.nunique() == 1 and ids.scale.eq("counts").all()
    cat = json.loads((P / "categories.json").read_text())
    ann = pd.read_table(W / "design/public/clusters.tsv").set_index("cluster")
    cell = np.load(P / "data" / str(ids.id.iat[0]) / "cell.npz")
    rows = np.concatenate([ref[a:b] for a, b in zip(ids.a, ids.b)])
    assert np.array_equal(cell["row"], rows) and np.array_equal(
        cell["unit"], np.repeat(ids.index, ids.keep)
    )
    assert np.min(cell["cluster"]) >= 0
    c = np.array(cat["cluster"])[cell["cluster"]]
    cm = ann.reindex(cat["cluster"])
    A = np.stack([(cm.lineage.eq(l) & cm.name.str.contains(p)).values for l, p in cells.values()])
    assert (A.sum(0) <= 1).all() and (A.sum(1) > 0).all()
    B = A[:, cell["cluster"]].astype(int)
    orig = pd.read_pickle(W / "cells23/private/282122.pkl")
    assert (orig.cluster.astype(str).values == c).all() and np.array_equal(orig.unit, cell["unit"])
    g = (P / "genes.txt").read_text().splitlines()
    cv = np.load(P / "cover.npy", mmap_mode="r")[ids.index].all(axis=0)
    indices = np.where(cv)[0]

    def work(r):
        unit = S / "core/units" / r.unit
        assert r.a == np.searchsorted(ref, r.start) and r.b == np.searchsorted(ref, r.stop)
        sl = np.load(unit / "final.npy")[ref[r.a : r.b] - r.start]
        x = sp.load_npz(S / r.matrix).tocsr()[sl]
        assert x.shape[0] == r.keep
        L = slice(r.local, r.local + r.keep)
        m = np.load(unit / "genes.npy")
        y = (sp.csr_matrix(B[:, L]) @ x).tocoo()
        ok = m[y.col] >= 0
        sums = (
            sp.coo_matrix((y.data[ok], (y.row[ok], m[y.col[ok]])), shape=(len(cells), len(g)))
            .tocsr()[:, indices]
            .toarray()
        )
        n = B[:, L].sum(1)
        depth = B[:, L] @ orig.depth.to_numpy()[L].astype(float)
        np.testing.assert_allclose(depth, np.bincount(y.row, weights=y.data, minlength=len(cells)))
        z = pd.DataFrame(sums, columns=np.array(g)[indices])
        z = z.loc[:, ~z.columns.duplicated()]
        z["subtype"] = list(cells)
        z["n"] = n
        z["depth"] = depth
        z["unit"] = r.Index
        return z

    with ThreadPoolExecutor(4) as ex:
        out = pd.concat(list(ex.map(work, ids.itertuples())), ignore_index=True)
    md = (
        orig.drop_duplicates("unit")
        .set_index("unit")[["donor", "diagnosis", "arm", "site", "inflammation", "treatment"]]
        .astype(str)
    )
    out = out.join(md, on="unit", validate="m:1")
    print(out.shape, out.groupby("subtype").n.sum())
    print(out.groupby(["arm", "treatment", "inflammation"]).size())
    out.to_pickle(Q / "raw.pkl")


if __name__ == "__main__":
    main()
