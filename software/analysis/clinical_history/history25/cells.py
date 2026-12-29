"""Localize transcripts to named cell types and check totals against the clinical pseudobulk."""

from analysis import *
import json, scipy.sparse as sp
from concurrent.futures import ThreadPoolExecutor

S = R / "reference_atlas"
P = W / "perstudy"


def main():
    ref = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    u = pd.read_table(P / "units.tsv")
    u = u[(u.project == "GEO/GSE282122") & (u.keep > 0)]
    assert u.id.nunique() == 1 and u.scale.eq("counts").all()
    ann = pd.read_table(W / "design/public/clusters.tsv").set_index("cluster")
    cell = np.load(P / "data" / str(u.id.iat[0]) / "cell.npz")
    rows = np.concatenate([ref[a:b] for a, b in zip(u.a, u.b)])
    assert np.array_equal(cell["row"], rows) and np.array_equal(
        cell["unit"], np.repeat(u.index, u.keep)
    )
    c = cell["cluster"]
    assert np.min(c) >= 0 and len(c) == u.keep.sum()
    labels = np.array(json.loads((P / "categories.json").read_text())["cluster"])
    genes = pd.read_pickle(Q / "complete.pkl")
    sig = pd.read_table(O / "History25_membership.tsv").set_index("program")
    panel = sorted(
        set(genes[(genes.contrast == "All") & (genes.q < 0.05)].gene)
        | set(sum(sig[sig.family == "Tissue"].genes.str.split("|"), []))
    )
    rn = (P / "genes.txt").read_text().splitlines()
    ix = np.array([rn.index(g) for g in panel])
    assert np.load(P / "cover.npy", mmap_mode="r")[u.index][:, ix].all()
    m = pd.read_pickle(W / "core22/private/measurements.pkl")[1]

    def work(r):
        v = S / "core/units" / r.unit
        sl = np.load(v / "final.npy")[ref[r.a : r.b] - r.start]
        x = sp.load_npz(S / r.matrix).tocsr()[sl]
        assert x.shape[0] == r.keep and (x.data >= 0).all() and (x.data == np.floor(x.data)).all()
        mp = np.load(v / "genes.npy")
        i, j = np.where(mp[:, None] == ix)
        y = x @ sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(x.shape[1], len(ix)))
        d = pd.DataFrame(y.toarray().astype("int64"), columns=panel)
        d["cluster"] = labels[c[r.local : r.local + r.keep]]
        d["depth"] = x.sum(1, dtype="int64").A1
        d["cells"] = 1
        v = d.groupby("cluster").sum().reset_index()
        v["unit"] = r.Index
        return v

    with ThreadPoolExecutor(5) as pool:
        out = pd.concat(list(pool.map(work, u.loc[m.index].itertuples())), ignore_index=True)
    out = out.join(ann[["lineage", "name"]], on="cluster", validate="m:1")
    assert out.name.notna().all()
    s = out.groupby("unit").sum(numeric_only=True)
    raw, dep = pd.read_pickle(W / "phenotype/private/sum_counts.pkl")
    np.testing.assert_array_equal(s[panel], raw.loc[s.index, panel])
    np.testing.assert_array_equal(s.depth, dep.loc[s.index])
    out.to_pickle(Q / "units.pkl")
    print(out.groupby(["lineage", "name"]).cells.sum().nlargest(20))


if __name__ == "__main__":
    main()
