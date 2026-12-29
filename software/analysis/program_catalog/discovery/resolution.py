"""Resolve the epithelium in named subsets. Test replicated reversals between sites."""

from lineage import *


def polarity():
    z = get("replicated.tsv").query("kind=='Full'")
    a = z.merge(z, on="family", suffixes=("1", "2"))
    a = a[
        ((a.dx1 + " " + a.site1) < (a.dx2 + " " + a.site2))
        & (a.site1.map(anatomy) != a.site2.map(anatomy))
    ].copy()
    a["p"] = np.minimum(1, 2 * np.minimum(np.maximum(a.up1, a.down2), np.maximum(a.up2, a.down1)))
    a["q"] = adj(a.p)
    a = a.sort_values("p")
    put(
        a[
            [
                "family",
                "name1",
                "dx1",
                "site1",
                "dx2",
                "site2",
                "mean1",
                "mean2",
                "median1",
                "median2",
                "blocks1",
                "blocks2",
                "p",
                "q",
            ]
        ].rename(columns={"name1": "name"}),
        "reversals.tsv.gz",
    )
    y = a[(a.q < 0.05) & (a.site1.isin(["Colon", "Ileum"])) & (a.site2 == "Skin")]
    print(len(a), len(a[a.q < 0.05]))
    print(
        y[["family", "dx1", "dx2", "site1", "median1", "median2", "q"]]
        .head(20)
        .to_string(index=False)
    )


def resolution():
    data = ss.data()
    sub = ["Epithelial", "Epithelial.10", "Epithelial.11", "MonoMac", "Fibroblast", "Endothelial"]
    namesub = (
        read(root.parent / "reference_atlas/report/Atlas_subtypes_named_key.tsv")
        .set_index("cluster")
        .name.to_dict()
    )
    r = []
    fkey = ["PF030", "PF068", "PF019", "PF075", "PF007", "PF004", "PF006", "PF011", "PF082"]
    gkey = list(dict.fromkeys(g for f in fkey for g in gs[f]))
    for s, x in data[data.cluster.isin(sub) & data.dx.isin(["02.01", "Ref"])].groupby("p"):
        if x.dx.nunique() < 2:
            continue
        tab, gn = ss.mat(s)
        gi = pd.Index(gn).get_indexer(gkey)
        known = gi >= 0
        ref = np.asarray(gkey)[known]
        for c, y in ss.eligible(x).groupby("cluster"):
            spec = ss.prep(y, "02.01")
            if spec is None:
                continue
            a, D, batch = spec
            X = residualize(D, a[["dn", "depth"]])
            if X is None:
                continue
            Z = np.log2(
                1
                + 1e6
                * tab[a.id.to_numpy()][:, gi[known]].toarray().astype(float)
                / a.depth.to_numpy()[:, None]
            )
            W = np.array([np.isin(ref, gs[f]) for f in fkey], float)
            ok = W.sum(1) >= 0.8 * np.array([len(gs[f]) for f in fkey])
            W = W / np.maximum(W.sum(1)[:, None], 1)
            mask = np.r_[ok & (W @ ((Z > 0).mean(0) >= 0.2) >= 0.5), (Z > 0).mean(0) >= 0.2]
            Y = np.column_stack([Z @ W.T, Z])
            b, l, h, p = fit(X, Y)
            m = (D["case"] == 1).to_numpy()
            i = pd.DataFrame(
                dict(
                    source=s,
                    block=a.block.iloc[0],
                    cell=c,
                    label=namesub.get(c, c),
                    feature=fkey + list(ref),
                    name=[names[f] for f in fkey] + list(ref),
                    kind=["program"] * len(fkey) + ["gene"] * len(ref),
                    case=m.sum(),
                    ref=(~m).sum(),
                    case_mean=Y[m].mean(0),
                    ref_mean=Y[~m].mean(0),
                    effect=b,
                    lo=l,
                    hi=h,
                    p=p,
                )
            )
            r.append(i[mask])
    t = pd.concat(r)
    t["q"] = t.groupby("kind").p.transform(adj)
    put(t, "resolution.tsv")
    print(
        t[
            (t.source == "0e5c75_ileum")
            & t.cell.str.contains("Epithelial")
            & (t.q < 0.05)
            & t.feature.isin(fkey + gs["PF068"] + gs["PF030"])
        ][["cell", "feature", "effect", "q"]].to_string(index=False)
    )


if __name__ == "__main__":
    polarity()
    resolution()
