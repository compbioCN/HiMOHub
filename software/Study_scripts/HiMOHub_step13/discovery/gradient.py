"""Do both arms of the epithelial contrast already shift in uninvolved ileum?"""

from lineage import *


def gradients():
    data = ss.data()
    s = "0e5c75_ileum"
    tab, gn = ss.mat(s)
    y = ss.eligible(
        data[
            (data.p == s)
            & data.cluster.isin(
                ["Epithelial", "Epithelial.10", "Epithelial.11", "MonoMac", "Fibroblast"]
            )
        ]
    )
    assert not y.duplicated(["cluster", "donor"]).any()
    t = []
    ids = ["PF004", "PF011", "PF068", "PF006", "PF007", "PF030", "PF019", "PF075"]
    for c, b in y.groupby("cluster"):
        for test in ["Uninflamed", "Inflamed", "Within CD"]:
            if test == "Within CD":
                a = b[b.dx != "Ref"].copy()
                a.loc[a.inflammation == "uninflamed", "dx"] = "Ref"
            else:
                a = b[(b.dx == "Ref") | (b.inflammation == test.lower())].copy()
            spec = ss.prep(a, "02.01")
            if spec is None:
                continue
            a, D, batch = spec
            X = residualize(D, a[["dn", "depth"]])
            if X is None:
                continue
            for k in ids:
                j = pd.Index(gn).get_indexer(gs[k])
                j = j[j >= 0]
                if len(j) < 0.8 * len(gs[k]):
                    continue
                Y = np.log2(
                    1
                    + 1e6
                    * tab[a.id.to_numpy()][:, j].toarray().astype(float)
                    / a.depth.to_numpy()[:, None]
                )
                if ((Y > 0).mean(0) >= 0.2).mean() < 0.5:
                    continue
                v = fit(X, Y.mean(1)[:, None])
                m = int(D["case"].sum())
                t.append([s, test, c, k, names[k], m, len(a) - m, *[q.item() for q in v]])
    r = pd.DataFrame(t, columns="source test cell family name case ref effect lo hi p".split())
    r["q"] = adj(r.p)
    put(r, "gradient.tsv")
    print(
        r[(r.family.isin(["PF068", "PF030", "PF019", "PF075"])) & (r.q < 0.05)][
            ["test", "cell", "family", "case", "ref", "effect", "q"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    gradients()


def paired():
    data = ss.data()
    s = "0e5c75_ileum"
    tab, gn = ss.mat(s)
    y = ss.eligible(
        data[
            (data.p == s)
            & (data.dx == "02.01")
            & data.cluster.isin(
                ["Epithelial", "Epithelial.10", "Epithelial.11", "MonoMac", "Fibroblast"]
            )
        ]
    ).copy()
    y.loc[y.inflammation == "uninflamed", "dx"] = "Ref"
    t = []
    ids = ["PF004", "PF011", "PF068", "PF006", "PF007", "PF030", "PF019", "PF075"]
    for c in ["Epithelial", "Epithelial.10", "Epithelial.11", "Fibroblast"]:
        h = y[y.cluster == c].set_index("sid")
        spec = ss.prep(y[(y.cluster == "MonoMac") & y.sid.isin(h.index)], "02.01")
        if spec is None:
            continue
        a, D, batch = spec
        b = h.loc[a.sid].reset_index()
        X = residualize(D, pd.concat([a[["dn", "depth"]], b[["dn", "depth"]]], axis=1))
        if X is None:
            continue
        for k in ids:
            j = pd.Index(gn).get_indexer(gs[k])
            j = j[j >= 0]
            if len(j) < 0.8 * len(gs[k]):
                continue
            Y = [
                np.log2(
                    1
                    + 1e6
                    * tab[r.id.to_numpy()][:, j].toarray().astype(float)
                    / r.depth.to_numpy()[:, None]
                )
                for r in [a, b]
            ]
            if min(((v > 0).mean(0) >= 0.2).mean() for v in Y) < 0.5:
                continue
            v = fit(X, (Y[0] - Y[1]).mean(1)[:, None])
            m = int(D["case"].sum())
            t.append([s, c, k, names[k], m, len(a) - m, *[q.item() for q in v]])
    r = pd.DataFrame(
        t, columns="source other family name inflamed uninflamed effect lo hi p".split()
    )
    r["q"] = adj(r.p)
    put(r, "matched.tsv")
    print(
        r[r.q < 0.05][["other", "family", "inflamed", "uninflamed", "effect", "q"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    paired()
