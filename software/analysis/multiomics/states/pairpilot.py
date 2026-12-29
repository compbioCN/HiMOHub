from groups import *

m, x = load("cell")
t = [u for u in G2["Effector genes"] if u in x]
print(t)


def data(x):
    return pd.DataFrame(
        {
            k: z(x.reindex(columns=v).mean(1))
            for k, v in {**g, U: G[U], "T": G2["T lineage markers"], "effector": t}.items()
        }
    )


sel = m[m.p.str.startswith("0e5c75") & (m.dx == "02.01") & (m.dn >= 20) & (m.depth >= 10000)]


def pair(site, cl):
    h = sel[(sel.tissue == site) & (sel.cluster == cl)].copy()
    h["idx"] = h.index
    return h.set_index("donor")


def corrsite(site, y):
    for term in ["load", "IFN", "S100", "balance"]:
        print(
            site,
            term,
            y[
                [
                    "Cyto",
                    "T",
                    "effector",
                    "T effector",
                    "M frac",
                    "T frac",
                    "M IFN",
                    "M S100",
                    "M load",
                    "T IFN",
                    "T Cyto",
                ]
            ]
            .corrwith(y[term])
            .round(3)
            .values,
        )


idx = pair("blood", "Total").index.intersection(pair("ileum", "Total").index)
for site in ["blood", "ileum"]:
    for cl in ["T", "MonoMac"]:
        idx = idx.intersection(pair(site, cl).index)
print(len(idx))
for site in ["blood", "ileum"]:
    h = pair(site, "Total").loc[idx]
    print(h[["inflammation", "n", "dn", "depth", "batch"]].head(2))
    q = pair(site, "T").loc[idx]
    j = pair(site, "MonoMac").loc[idx]
    y = data(x.loc[h.idx]).rename(columns={U: "Cyto"})
    y["load"] = z(y.IFN + y.S100)
    y["balance"] = z(y.IFN - y.S100)
    b = data(x.loc[q.idx])
    u = data(x.loc[j.idx])
    y["T IFN"] = b.IFN
    y["T Cyto"] = b[U]
    y["T effector"] = b.effector
    y["M IFN"] = u.IFN
    y["M S100"] = u.S100
    y["M load"] = u.IFN + u.S100
    y["M frac"] = (j.dn / j.n).values
    y["T frac"] = (q.dn / q.n).values
    D = np.stack(
        [
            np.ones(len(h)),
            np.log(h.depth),
            np.log(h.n),
            h.inflammation.eq("inflamed"),
            h.age_num,
            h.sex.eq("female"),
        ],
        axis=1,
    )
    corrsite(site, y)
    y = pd.DataFrame(res(D, y.values), columns=y.columns)
    corrsite(site + " Adj", y)
    print("mnp", np.corrcoef(y["M load"], y["T effector"])[0, 1])
    print(
        "T adj",
        np.corrcoef(res(y[["M frac", "T frac"]].values, y[["load", "Cyto"]].values).T)[0, 1],
    )
g0 = pd.read_table(V / "mucosa_expression.tsv")
m0 = pd.read_table(V / "mucosa_meta.tsv")
for dx, h in m0.groupby("dx"):
    X = data(g0.loc[h.index])
    print(dx)
    for s in [[], ["PTPRC", "CD68", "EPCAM"], ["PTPRC", "CD68", "EPCAM", "IPSS", "pathology"]]:
        D = mat(h, ["age", "female", "ileal", "resected", "Berlin"] + s)
        J = z(res(D, X.values))
        print(s, np.round(np.corrcoef(np.column_stack([z(J[:, 0] + J[:, 1]), J]).T)[0], 2))
