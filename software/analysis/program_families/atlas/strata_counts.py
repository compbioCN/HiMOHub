from lib import *
from multiprocessing import get_context

out = P / "foundation"


def unit_count(cmd):
    u, h = cmd
    t = read_csr(prev / "pseudobulk" / (u + ".npz"))[h.unit_row.to_numpy()]
    assert np.allclose(t.sum(1).A1, h.mapped)
    g = h.groupby(["uid", "lineage"], sort=False)
    W = sp.csr_matrix((np.ones(len(h), dtype="i"), (g.ngroup(), np.arange(len(h)))))
    b = g[["n", "mapped"]].sum().reset_index()
    b["unit"] = u
    b["unit_row"] = np.arange(len(b))
    v = W @ t
    assert np.allclose(v.sum(1).A1, b.mapped)
    sp.save_npz(out / "by_class" / (u + ".npz"), v, compressed=False)
    return b


if __name__ == "__main__":
    (out / "by_class").mkdir(exist_ok=True)
    for k in ["lineage", "cluster"]:
        s = selected()
        v = s[
            (s.lineage.eq(s.cluster) if k == "lineage" else s.lineage.ne(s.cluster))
            & s.cluster.ne("Total")
        ].copy()
        write(v, out / ("matrix_rows_" + k + ".tsv.gz"))
        prop = v.pivot(index="sid", columns="cluster", values="dn").fillna(0)
        assert np.array_equal(
            prop.sum(1).values, s[s.cluster == "Total"].set_index("sid").loc[prop.index].dn.values
        )
        prop.div(prop.sum(1), axis=0).to_csv(
            out / ("donor_fraction_" + k + ".tsv.gz"), sep="\t", float_format="%.9g"
        )
    a = df(prev / "strata.tsv.gz")
    code = [
        "unit",
        "block",
        "project",
        "modality",
        "donor",
        "tissue",
        "reference_class",
        "disease",
        "diagnosis_code",
        "site",
        "treatment",
        "inflammation",
        "source_context",
        "scale",
    ]
    a["uid"] = a.groupby(code, sort=False).ngroup()
    v = a[(a.donor != "") & (a.scale == "counts")].copy()
    assert v.n.sum() == 15742936
    write(
        v[["uid", "lineage", "cluster", "unit", "unit_row", "measurement_id", "n", "mapped"]],
        out / "all_rows_cluster.tsv.gz",
    )
    with get_context("fork").Pool(8) as pool:
        r = pool.map(unit_count, v.groupby("unit"), chunksize=1)
    b = pd.concat(r)
    assert b.n.sum() == v.n.sum()
    write(b, out / "all_rows_lineage.tsv.gz")
    print(len(b), len(v), b.n.sum(), v.uid.nunique(), flush=True)
