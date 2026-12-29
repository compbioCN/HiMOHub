from analysis14 import *

keys = ["A20", "A21", "A1049", "A1050", "A1051", "A1073", "A1109", "B124", "A16", "A258"]
out = []
for k in keys:
    g = gene_delta(k)
    if k in ["A20", "A21"]:
        b = a[(a.model == k) & (a.arm == "case")]
        src = met[met.job == m.at[k, "contrast"].split("__")[0]].set_index("sample_id")
        g = g.rename(index=b.set_index("pair").sid.map(src.subject).to_dict())
    assert set(g.index) == set(panel[k][-1].index), k
    g = g.reindex(panel[k][-1].index)
    for f in panel[k][-1].columns:
        if CH in book.loc[f, "genes"].split("|"):
            continue
        vals = panel[k][-1][f]
        r, p = stats.spearmanr(g[CH], vals)
        out.append(
            dict(
                model=k,
                project=m.at[k, "project"],
                block=m.at[k, "block"],
                drug=m.at[k, "drug"],
                site=m.at[k, "tissue"],
                n=len(vals),
                feature=name(f),
                r=r,
                p=p,
            )
        )
s = pd.DataFrame(out)
s["q"] = bh(s.p)
save(s, "cochanges")


def collapse(g):
    w = g.n - 3
    return pd.Series({"n": sum(g.n), "z": np.average(np.arctanh(g.r), weights=w), "w": sum(w)})


collapsed = (
    s.groupby(["feature", "block", "project"]).apply(collapse, include_groups=False).reset_index()
)


def pool(g):
    w = g.w.values
    z = g.z.values
    k = len(z)
    q = np.sum(w * (z - np.average(z, weights=w)) ** 2)
    tau = max(0, (q - k + 1) / (w.sum() - (w**2).sum() / w.sum()))
    w = 1 / (1 / w + tau)
    avg = np.average(z, weights=w)
    se = np.sqrt(max(1, np.sum(w * (z - avg) ** 2) / (k - 1)) / w.sum())
    dd = stats.t.ppf(0.975, k - 1) * se
    p = stats.t.sf(abs(avg / se), k - 1) * 2
    return dict(
        n=int(sum(g.n)),
        blocks=k,
        positive=int(sum(z > 0)),
        rho=np.tanh(avg),
        lo=np.tanh(avg - dd),
        hi=np.tanh(avg + dd),
        p=p,
    )


res = pd.DataFrame(
    [dict(feature=k, **pool(g)) for k, g in collapsed.groupby("feature") if len(g) >= 4]
)
res["q"] = bh(res.p)
save(res.sort_values("q"), "cochange_summary")
print(res.sort_values("p").head(9).to_string(index=False))
print(
    s[s.feature.isin(["Hyaluronan turnover", "Perivascular matrix organization"])][
        ["feature", "model", "n", "r"]
    ]
)


def hold(g):
    gut = g.project.isin(["GEO/GSE92415", "GEO/GSE112366"])
    S = g[~gut]
    U = g[gut]
    z = g.z.values
    w = g.w.values
    X = np.column_stack([~gut, gut]).astype(float)
    H = np.linalg.inv((X.T * w) @ X)
    b = H @ (X.T * w) @ z
    Q = np.sum(w * (z - X @ b) ** 2)
    tau = max(0, (Q - len(g) + 2) / (w.sum() - np.trace(H @ (X.T * w**2) @ X)))
    w = 1 / (1 / w + tau)
    H = np.linalg.inv((X.T * w) @ X)
    b = H @ (X.T * w) @ z
    k = len(g) - 2
    f = max(1, np.sum(w * (z - X @ b) ** 2) / k)
    sd = np.sqrt(H.sum() * f)
    stat = b[0] - b[1]
    rad = stats.t.ppf(0.975, k) * sd
    return dict(
        skin_r=np.tanh(b[0]),
        gut_r=np.tanh(b[1]),
        n_skin=int(S.n.sum()),
        n_gut=int(U.n.sum()),
        studies_skin=len(S),
        studies_gut=len(U),
        delta_z=stat,
        lo=stat - rad,
        hi=stat + rad,
        p=2 * stats.t.sf(abs(stat / sd), k),
    )


def eligible(g):
    ng = g.project.isin(["GEO/GSE92415", "GEO/GSE112366"]).sum()
    return ng == 2 and len(g) >= 5


sites = pd.DataFrame(
    [dict(feature=k, **hold(g)) for k, g in collapsed.groupby("feature") if eligible(g)]
)
sites["q"] = bh(sites.p)
save(sites.sort_values("p"), "site_interaction")
print(len(sites), sites.sort_values("p").head(6).to_string(index=False))
