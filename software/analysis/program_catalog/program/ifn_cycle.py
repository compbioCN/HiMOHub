"""Check if any innate IFN vs T cycling link remains after conditioning on T-cell IFN."""

from network import *

if __name__ == "__main__":
    os.chdir(here9)
    data = ss.data()
    t = df("network").query('fa=="PF004" and fb=="PF006" and right=="T"')
    t = t.copy()
    z = []
    for row in t.itertuples():
        p = row.p
        X, g = ss.mat(p)
        Y = data[data.p == p]
        a, b, D = inputs(ss.eligible(Y), row.left, row.right, row.dx)

        def score(k, s):
            mask = np.isin(g, G[s])
            return np.log2(
                1 + 1e6 * X[k.id.values][:, mask].toarray() / k.depth.values[:, None]
            ).mean(1)

        M = score(a, "PF004")
        T = score(b, "PF006")
        I = score(b, "PF004")
        for j, v in enumerate([D.values, np.c_[D.values, I]]):
            r, d = residual(v, np.c_[M, T])
            rho = test(r, d)[0]
            z.append(
                dict(
                    edge=row.edge,
                    left=row.left,
                    p=p,
                    dx=row.dx,
                    block=row.block,
                    n=row.n,
                    conditional=j,
                    rho=rho,
                    df0=d - 1,
                    pval=2 * student.sf(abs(rho) * np.sqrt((d - 1) / (1 - rho**2)), d - 1),
                )
            )
    u = pd.DataFrame(z)
    u["q"] = u.groupby("conditional").pval.transform(bh)
    put(u, "innate_cycle")
    print(
        u.query('p in ["218acb_blood","cdabcf_blood"]')[
            ["left", "p", "n", "conditional", "rho", "pval", "q"]
        ].to_string(index=False)
    )
