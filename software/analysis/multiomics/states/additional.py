"""Cell-specific pairing and consistent program membership across blood and ileum."""

from basis import *
from sklearn.decomposition import PCA
from scipy.optimize import linear_sum_assignment

M, X = load("cell")


def track():
    sel = M[M.p.str.startswith("0e5c75") & (M.dx == "02.01") & (M.dn >= 20) & (M.depth >= 10000)]

    def idx(site, k):
        s = sel[(sel.tissue == site) & (sel.cluster == k)].copy()
        s["idx"] = s.index
        return s.set_index("donor", verify_integrity=True)

    c = ["Total", "MonoMac", "T"]
    sites = ["blood", "ileum"]
    ids = idx("blood", "Total").index
    for site in sites:
        for cl in c:
            ids = ids.intersection(idx(site, cl).index)
    assert len(ids) == 64
    meta = {k: [idx(site, k).loc[ids] for site in sites] for k in c}
    Y = {k: [X.loc[s.idx].reset_index(drop=True) for s in rows] for k, rows in meta.items()}

    def design(k):
        blood, gut = meta[k]
        return np.column_stack(
            [
                np.ones(len(ids)),
                gut.age_num,
                gut.sex.eq("female"),
                gut.inflammation.eq("inflamed"),
                np.log(blood.depth),
                np.log(gut.depth),
                np.log(blood.dn),
                np.log(gut.dn),
            ]
        )

    dif = pd.read_table("tracking_difference.tsv")
    scoreList = (
        pd.read_table("tracking_genes.tsv")
        .set_index(["feature", "cluster"])
        .genes.str.split("|", regex=False)
        .to_dict()
    )
    rows = []
    v = []
    u = []
    prog = "IL1R2-associated myeloid response"
    for r in dif.itertuples():
        genes = scoreList[r.feature, r.cluster]
        for k in [r.cluster, "Total"]:
            D = design(k)
            d = len(ids) - np.linalg.matrix_rank(D) - 1
            xy = np.stack([z(res(D, z(a[genes].values).mean(1))) for a in Y[k]], axis=1)
            a = corr(*xy.T, d)
            assert abs(a["r"] - (r.r if k == r.cluster else r.total_r)) < 2e-8
            row = dict(
                feature=r.feature, matched_to=r.cluster, subset=k, n=len(ids), n_genes=len(genes)
            )
            rows.append(dict(**row, **a))
            u.append(
                pd.DataFrame(xy, columns=["blood", "ileum"]).assign(
                    **row, pair=np.arange(len(ids)) + 1
                )
            )
            if r.feature == prog and r.cluster == "MonoMac":
                b, l = [z(res(D, z(a[genes].values))) for a in Y[k]]
                for j, gene in enumerate(genes):
                    t = corr(b[:, j], l[:, j], d)
                    lo, hi = np.tanh(np.arctanh(t["r"]) + np.array([-1, 1]) * 1.96 / (d - 1) ** 0.5)
                    v.append(dict(gene=gene, subset=k, n=len(ids), **t, lo=lo, hi=hi))
    out = tab(
        "matched_tracking",
        bh(rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)).sort_values("p"),
    )
    tab("matched_points", pd.concat(u, ignore_index=True))
    print(out[(out.feature == prog) & (out.matched_to == "MonoMac")])
    g = tab("individual_genes", bh(pd.DataFrame(v)).sort_values("p"))
    print(g.query("q<0.05 or gene=='IL1R2'").round(4).to_string(index=False))


def projected():
    d = pd.read_table(V / "donor_scores.tsv")
    key = d.iloc[:, 5:13]
    full = PCA(n_components=3, svd_solver="full").fit(key.values)
    A = full.components_.T
    w = []
    orient = np.sign(A[[0, 2, 5], range(3)])
    A *= orient
    s = []
    b = []
    for name in sorted(d.source.unique()):
        mask = d.source != name
        p = PCA(n_components=3, svd_solver="full").fit(key.values[mask])
        test = key.values[~mask]
        sc = p.components_.T
        cols = linear_sum_assignment(-np.abs(A.T @ sc))[1]
        h = sc[:, cols] * np.sign((sc[:, cols] * A).sum(0))
        b.append(pd.DataFrame((test - p.mean_) @ h, columns=["x", "y", "z"]).assign(source=name))
        for j in range(3):
            ff = h[:, j]
            for i, feature in enumerate(key.columns):
                w.append(
                    dict(
                        held_out=name,
                        component=j + 1,
                        name=feature,
                        weight=ff[i],
                        training_rank=cols[j] + 1,
                        projection=ff @ A[:, j],
                        ratio=p.explained_variance_ratio_[cols[j]],
                    )
                )
            s.append(
                dict(
                    held_out=name,
                    component=j + 1,
                    projection=ff @ A[:, j],
                    ratio=p.explained_variance_ratio_[cols[j]],
                    training_rank=cols[j] + 1,
                    variance_in_test=np.var((test - p.mean_) @ ff, ddof=1)
                    / np.var(test, axis=0, ddof=1).sum(),
                )
            )
    z = tab("heldout_axes", w)
    tab("projection_heldout", pd.concat(b))
    print(tab("axis_scores", s).round(3).to_string(index=False))
    print(z.groupby(["name", "component"]).weight.mean().unstack().round(3).to_string())


if __name__ == "__main__":
    track()
    projected()
