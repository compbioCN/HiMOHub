"""Cell-type localization in named donor profiles and matched lineage differences."""

from transfer import *

sys.path.insert(0, str(root.parent / "program_discovery/discovery"))
import common as ss

os.chdir(ss.d)
lin = ["MonoMac", "Fibroblast", "Endothelial", "Epithelial"]


def residualize(D, C):
    X = D.to_numpy(float)
    for c in np.log1p(C.to_numpy(float)).T:
        Z = np.column_stack([X, c - c.mean()])
        if np.linalg.matrix_rank(Z) == Z.shape[1]:
            X = Z
    if len(X) - X.shape[1] < 5 or np.min(1 - (np.linalg.pinv(X).T * X).sum(1)) < 1e-6:
        return None
    return X


def work(p):
    z = data[data.p == p].sort_values("id")
    assert np.array_equal(z.id, np.arange(len(z)))
    u = ss.eligible(z[z.cluster.isin(lin)]).reset_index(drop=True)
    if u.empty or u.dx.nunique() < 2:
        return []
    assert not u.duplicated(["cluster", "sid"]).any()
    M, g = ss.mat(p)
    j = pd.Index(g).get_indexer(genes)
    good = j >= 0
    ref = np.array(genes)[good]
    expr = M[u.id.to_numpy()][:, j[good]].toarray().astype(float)
    Z = np.log2(1 + 1e6 * expr / u.depth.to_numpy()[:, None])
    W = np.array([np.isin(ref, g) for g in gs.values()], float)
    coverage = W.sum(1) >= 0.8 * np.array([len(g) for g in gs.values()])
    W = W / np.maximum(W.sum(1)[:, None], 1)
    S = Z @ W.T
    seq = []
    for c, sel in u.groupby("cluster"):
        for dx in ss.gg(sel):
            result = ss.prep(sel, dx)
            if result is None:
                continue
            a, D, batch = result
            for other in [""] + [v for v in lin if lin.index(v) > lin.index(c)]:
                b = u[u.cluster == other].set_index("sid")
                take = a.sid.isin(b.index).values if other else np.ones(len(a), bool)
                if other:
                    spec = ss.prep(a[take], dx)
                    if spec is None:
                        continue
                    y, G, adjust = spec
                else:
                    y, G, adjust = a, D, batch
                R = y[["dn", "depth"]]
                ix = u.id.map(dict(zip(y.id, range(len(y)))))
                ix = u.index[ix.notna()].to_numpy()
                assert np.array_equal(y.id.to_numpy(), u.iloc[ix].id.to_numpy())
                V = S[ix]
                q = coverage & (W @ ((Z[ix] > 0).mean(0) >= 0.2) >= 0.5)
                if other:
                    h = b.loc[y.sid]
                    R = pd.concat([R, h[["dn", "depth"]].reset_index(drop=True)], axis=1)
                    iy = pd.Index(u.id).get_indexer(h.id)
                    assert min(iy) >= 0
                    q = q & (W @ ((Z[iy] > 0).mean(0) >= 0.2) >= 0.5)
                    V = V - S[iy]
                X = residualize(G, R)
                if X is None:
                    continue
                beta, lo, hi, pval = fit(X, V)
                m = G["case"].sum()
                seq.append(
                    pd.DataFrame(
                        dict(
                            family=list(gs),
                            name=list(names.values()),
                            source=p,
                            block=y.block.iloc[0],
                            tissue=y.tissue.iloc[0],
                            modality=y.modality.iloc[0],
                            dx=dx,
                            lineage=c,
                            other=other or "none",
                            case=int(m),
                            ref=int(len(X) - m),
                            batch=adjust,
                            effect=beta,
                            lo=lo,
                            hi=hi,
                            p=pval,
                        )
                    )[q]
                )
    return seq


if __name__ == "__main__":
    data = ss.data()
    with get_context("fork").Pool(4) as pool:
        r = pd.concat([v for w in pool.map(work, data.p.unique()) for v in w], ignore_index=True)
    r["test"] = np.where(r.other == "none", "case", "interaction")
    r["q"] = r.groupby("test").p.transform(adj)
    put(r, "lineages.tsv")
    print(r.groupby("test").size())
    print(r[(r.q < 0.05)].groupby(["source", "dx", "lineage", "other"]).size().to_string()[:1700])
    print(
        r[
            r.family.isin(["PF068", "PF082", "PF030", "PF044", "PF060", "PF074", "PF048"])
            & (r.q < 0.05)
        ][["family", "source", "dx", "lineage", "other", "effect", "q"]].to_string(index=False)[
            :2100
        ]
    )
