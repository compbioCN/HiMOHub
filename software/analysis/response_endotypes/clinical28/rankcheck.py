"""Independent method check using paired site contrasts and patient bootstrap."""

from validate import *


def run():
    t, x, m, y, u = pd.read_pickle(P / "inputs.pkl")
    ref = m.groupby("pid").nancy.transform("count").eq(0)
    Y = (y - y.loc[ref].mean()) / y.loc[ref].std(ddof=0)
    v, _, B = pd.read_pickle(P / "models.pkl")["Full"]
    h = v[v.nancy.notna()].copy()
    h = h[h.groupby("pid").site.transform("nunique").gt(1)]
    ids = h.sort_values(["pid", "site"], kind="stable").groupby("pid")
    l = ids.head(1)
    r = ids.tail(1)
    assert l.pid.to_list() == r.pid.to_list() and (l.site.to_numpy() != r.site.to_numpy()).all()
    rng = np.random.default_rng(17128)
    out = []
    for label in ["Full", "No S100"]:
        U = B.copy()
        if label == "No S100":
            for term in ["S100 response", "Epithelial stress"]:
                g = [k for k in genes()[term] if k in Y and not k.startswith("S100")]
                U[term] = Y[g].mean(axis=1)
                U[term] = (U[term] - U.loc[ref, term].mean()) / U.loc[ref, term].std(ddof=0)
        d = U.loc[r.index].set_axis(l.pid) - U.loc[l.index].set_axis(l.pid)
        for g, dd in [
            ("All", l),
            ("Remission", l[l.endoremiss == 1]),
            ("UC", l[l.dx == "UC"]),
            ("CD", l[l.dx == "CD"]),
        ]:
            a = d.loc[dd.pid, ["S100", "S100 response", "Epithelial stress"]].values

            def calc(p):
                z = stats.rankdata(a[p], axis=1)
                z -= z.mean(axis=1, keepdims=True)
                z /= np.sqrt((z * z).sum(axis=1, keepdims=True))
                return (z[:, :, 1:] * z[:, :, :1]).sum(axis=1)

            res = calc(np.arange(len(a))[None])[0]
            y0 = np.concatenate([calc(rng.integers(len(a), size=(100, len(a)))) for _ in range(50)])
            lo, hi = np.quantile(y0[:, 0] - y0[:, 1], [0.025, 0.975])
            out.append([label, g, len(a), *res, res[0] - res[1], lo, hi])
    df = pd.DataFrame(
        out, columns="version scope people myeloid epithelial difference lo hi".split()
    )
    print(df.round(4).to_string(index=False))
    save(df, "ranks")


if __name__ == "__main__":
    run()
