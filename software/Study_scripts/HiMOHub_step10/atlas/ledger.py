from lib import *
from multiprocessing import get_context

out = P / "foundation"
out.mkdir(exist_ok=True)


def extra(cmd):
    p, x = cmd
    z = x[x.keep]
    rows = []
    if z.empty:
        return []
    arrs = []
    for u, h in z.groupby("unit", sort=False):
        X = read_csr(prev / "pseudobulk" / (u + ".npz"))[h.unit_row.to_numpy()]
        assert np.allclose(X.sum(1).A1, h.mapped)
        arrs.append(X)
        rows.extend(h.index)
    v = z.loc[rows].copy().reset_index(drop=True)
    X = sp.vstack(arrs, format="csr")
    gids = np.flatnonzero(
        measured[v.measurement_id.unique()].sum(0).A1 == v.measurement_id.nunique()
    )
    if len(gids) < 5000:
        return []
    X = X[:, gids]
    Y = X
    vv = v.copy()
    vv["cluster"] = vv.lineage
    g = vv.groupby(["uid", "cluster"], sort=False)
    W = sp.csr_matrix((np.ones(len(v), dtype="i"), (g.ngroup(), np.arange(len(v)))))
    b = g.n.sum().reset_index()
    b = b.merge(
        v[
            [
                "uid",
                "donor",
                "project",
                "block",
                "tissue",
                "modality",
                "lineage",
                "diagnosis_code",
                "reference_class",
            ]
        ]
        .drop_duplicates()
        .rename(columns={"lineage": "cluster"}),
        on=["uid", "cluster"],
        validate="1:1",
    )
    a = pd.concat([v[b.columns], b], ignore_index=True)
    Y = sp.vstack((X, W @ X), format="csr")
    assert (Y.sum(1).A1 >= 0).all()
    a["depth"] = Y.sum(1).A1
    a["p"] = p
    a["id"] = np.arange(len(a))
    a = a.rename(columns={"n": "dn"})
    sp.save_npz(out / (p + ".npz"), Y, compressed=False)
    np.save(out / (p + ".genes.npy"), gids)
    return a


if __name__ == "__main__":
    a = df(prev / "strata.tsv.gz")
    assert a.n.sum() == 23031807
    s = selected()
    g = s[s.cluster == "Total"]
    used = df(prev / "viz/used.tsv")
    write(g.assign(fitted=g.sid.isin(used.sid)), out / "samples.tsv")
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
    h = a.groupby(["uid"] + code, sort=False, as_index=False)[["n", "mapped"]].sum()
    h["role"] = "descriptive"
    h.loc[h.donor.ne("") & h.scale.eq("counts"), "role"] = "donor_count"
    h["eligible"] = (
        h.role.eq("donor_count")
        & h.treatment.ne("Post")
        & h.tissue.ne("")
        & ~h.project.isin(g.project)
    )
    crit = ["project", "tissue", "modality"]
    t = h[h.eligible].sort_values("n", ascending=False).drop_duplicates(crit + ["donor"]).copy()
    t["p"] = t.groupby(crit).ngroup().map("ex{:04d}".format)
    t = t[t.groupby("p").uid.transform("size") >= 15]
    h["extra"] = h.uid.map(t.set_index("uid").p).fillna("")
    write(h, out / "all_sample_strata.tsv.gz")
    assert h[h.donor.ne("")].n.sum() == 15801573 and h[h.role == "donor_count"].n.sum() == 15742936
    for c in ["lineage", "cluster"]:
        w = a.pivot_table(
            values="n", columns=c, index="uid", aggfunc="sum", fill_value=0
        ).sort_index()
        assert np.array_equal(w.sum(1).values, h.sort_values("uid").n)
        w.to_csv(out / ("composition_" + c + ".tsv.gz"), sep="\t")
        (w.div(w.sum(1), axis=0)).to_csv(
            out / ("fraction_" + c + ".tsv.gz"), sep="\t", float_format="%.7g"
        )
        v = s[s.lineage.eq(s.cluster) if c == "lineage" else s.lineage.ne(s.cluster)].copy()
        v = v[v.cluster != "Total"].copy()
        write(v, out / ("matrix_rows_" + c + ".tsv.gz"))
        prop = v.pivot(index="sid", columns="cluster", values="dn").fillna(0).astype(int)
        prop.div(prop.sum(1), axis=0).to_csv(
            out / ("donor_fraction_" + c + ".tsv.gz"), sep="\t", float_format="%.7g"
        )
    a["p"] = a.uid.map(t.set_index("uid").p)
    a["keep"] = a.p.notna()
    print("screen", len(h), len(t), t.p.nunique(), flush=True)
    with get_context("fork").Pool(10) as pool:
        result = pool.map(extra, a[a.keep].groupby("p"), chunksize=1)
    x = pd.concat([v for v in result if len(v)], ignore_index=True)
    write(x, out / "extra.tsv.gz")
    print(x.shape, x.p.nunique())
