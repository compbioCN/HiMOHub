from network import *

np.seterr(over="ignore", divide="ignore", invalid="ignore")


def partial(z, omit=None):
    d = z.dx.nunique()
    m = len(z)
    if d < 2:
        return (np.nan, np.nan, np.nan)
    keys = z.dx.values
    ps = []
    for sign in [1, -1]:
        raw = np.where(sign * z.rho > 0, z.pval / 2, 1 - z.pval / 2)
        pblock = np.partition(raw, 1)[1] * (m - 1)
        pdiag = [min(raw[keys == k]) * sum(keys == k) for k in set(keys)]
        ps.append(max(pblock, np.partition(pdiag, 1)[1] * (d - 1)))
    return min(1, 2 * min(ps)), 1 if ps[0] <= ps[1] else -1, d


def disease(t, filename="cross_network"):
    records = []
    for edge, z in t.groupby("edge"):
        a, b, c = partial(z)
        if np.isnan(a):
            continue
        records.append(
            dict(
                edge=edge,
                pval=a,
                sign=b,
                diseases=c,
                n=z.n.sum(),
                sources=len(z),
                median=z.rho.median(),
                n_tissues=z.tissue.nunique(),
                loo_min=min(b * (sum(z.rho) - z.rho) / (len(z) - 1)),
                loo_max=max(b * (sum(z.rho) - z.rho) / (len(z) - 1)),
            )
        )
    x = pd.DataFrame(records)
    x["q"] = bh(x.pval)
    put(x.sort_values("q"), filename)


def boot(p):
    seed = int(p[:6], 16)
    rng = np.random.default_rng(seed)
    x = ss.eligible(data[data.p == p])
    X, g = ss.mat(p)
    gi = pd.Index(g).get_indexer(genes)
    good = gi >= 0
    F = np.array(genes)[good]
    Z = np.log2(
        1
        + 1e6 * X[:, gi[good]].toarray() / data[data.p == p].sort_values("id").depth.values[:, None]
    )
    zz = []
    full = []
    for dx, l, r in (
        t.loc[(t.p == p) & (t.q_d < 0.05), ["dx", "left", "right"]].drop_duplicates().values
    ):
        h = t[(t.p == p) & (t.dx == dx) & (t.left == l) & (t.right == r) & (t.q_d < 0.05)]
        a, b, D = inputs(x, l, r, dx)
        S = []
        for k in h.itertuples():
            row = gm.loc[k.edge]
            S.append(
                [
                    Z[j.id][:, np.isin(F, row[f"genes_{v}"].split("|"))].mean(1)
                    for j, v in [(a, "l"), (b, "r")]
                ]
            )
        U = np.array(S).transpose(2, 1, 0).reshape(len(a), -1)
        I = np.array(
            [Z[j.id][:, np.isin(F, G["PF004"][i::2])].mean(1) for i, j in enumerate([a, b])]
        ).T
        meta = h[
            ["edge", "p", "dx", "n", "case", "ref", "r_case", "r_ref", "d_z", "p_d", "q_d"]
        ].copy()
        boots = {}
        for col, idx in [("case", D.case.values > 0), ("ref", D.case.values == 0)]:
            X0 = D.values[idx]
            Y = U[idx]
            R, deg = residual(X0, Y)
            V = test(R, deg)
            assert np.max(abs(V - h["r_" + col])) < 1e-7
            meta["rank_" + col] = test(residual(X0, ss.stats.rankdata(Y, axis=0))[0], deg)
            meta["ifn_" + col] = test(residual(np.c_[X0, I[idx]], Y)[0], deg)
            for j, e in enumerate(h.edge):
                full.append(
                    pd.DataFrame(
                        dict(
                            edge=e,
                            p=p,
                            dx=dx,
                            group=col,
                            sid=a.sid[idx],
                            left=R[:, j],
                            right=R[:, j + len(h)],
                        )
                    )
                )
            boot = []
            for j in range(1500):
                ii = rng.integers(0, len(Y), len(Y))
                q, r0 = residual(X0[ii], Y[ii])
                boot.append(test(q, r0))
            boots[col] = np.array(boot)
            meta["lo_" + col], meta["hi_" + col] = np.nanquantile(
                boots[col], [0.025, 0.975], axis=0
            )
        meta["lo_delta"], meta["hi_delta"] = np.nanquantile(
            boots["case"] - boots["ref"], [0.025, 0.975], axis=0
        )
        zz.append(meta)
    return pd.concat(zz), pd.concat(full)


if __name__ == "__main__":
    os.chdir(here9)
    t = df("network")
    gm = df("edge_genes").set_index("edge")
    disease(t)
    data = ss.data()
    with ss.get_context("fork").Pool(3) as pool:
        out = pool.map(boot, t.loc[t.q_d < 0.05, "p"].unique())
    put(pd.concat([r[0] for r in out]), "rewiring")
    put(pd.concat([r[1] for r in out]), "residuals")
