from inputs import *

allx = pd.read_pickle(W / "expression/private/scores.pkl")
d = allx[allx.arm == "case"].copy()
held = ["206285", "112366", "92415", "76925", "48452", "89632", "268958", "14580"]
is_hold = d.project.str.split("GSE").str[-1].isin(held)
train = d.loc[~is_hold]
evinfo = cat[["signature", "theme"]].copy()
evinfo["sources_measured"] = train.groupby("source")[cat.index].count().gt(0).sum()
sel = evinfo.sources_measured.ge(0.8 * train.source.nunique()) & ~evinfo.theme.eq("Sex linked")
f = cat.index[sel].tolist()


def tensor(g):
    y = g[f].fillna(0).values
    return y.T @ y / len(g)


C = np.stack([tensor(t) for _, t in train.groupby("source")])


def eigen(c):
    l, v = np.linalg.eigh(c.mean(axis=0))
    v = v[:, ::-1]
    l = l[::-1]
    v *= np.sign(v[abs(v).argmax(0), np.arange(len(v))])
    return l / l.sum(), v


l, VV = eigen(C)
if __name__ == "__main__":
    print(len(train), train.source.nunique(), train.disease.nunique(), len(f), l[:10])
    U = pd.DataFrame(VV, index=f)
    for j in range(7):
        print(j + 1, U[j].nlargest(5).round(2).to_dict(), U[j].nsmallest(4).round(2).to_dict())
    print(
        "corr",
        np.round(
            np.corrcoef(
                np.c_[
                    (train[f].fillna(0) @ VV[:, :6]),
                    train[["Intensity", "Balance", "M", "T", "E", "F"]],
                ].T
            )[:6, 6:],
            3,
        ),
    )
    print(
        "rep",
        np.percentile(
            [
                [abs(np.dot(eigen(np.delete(C, i, axis=0))[1][:, k], VV[:, k])) for k in range(6)]
                for i in range(len(C))
            ],
            [0, 50],
            axis=0,
        ),
    )
    print(train.groupby("source")[f].count().gt(0).sum(axis=1).describe())
