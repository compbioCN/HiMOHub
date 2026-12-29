from branch import *

focus = ["MonoMac", "Fibroblast", "Endothelial", "Epithelial"]
ex = set(G["PF001"])
members = {k: tuple(g for g in l if g not in ex) for k, l in G.items() if len(set(l) - ex) >= 4}
types = {"Program": members, "Gene": {g: (g,) for g in genes if g not in ex}}


def unit(a, typ):
    ix = a.rid.values
    K = design([a])
    df = len(a) - np.linalg.matrix_rank(K) - 1
    if df < 5:
        return {}
    val, cover = score(tuple(G["PF001"]))
    if not np.isfinite(val[ix]).all() or min(cover[ix].mean(), (val[ix] > 0).mean()) < 0.2:
        return {}
    vals = [val[ix]]
    keys = []
    for k, g in types[typ].items():
        u, v = score(g)
        if not np.isfinite(u[ix]).all() or v[ix].mean() < 0.20 or (u[ix] > 0).mean() < 0.65:
            continue
        keys.append(k)
        vals.append(u[ix])
    U = residual(K, np.column_stack(vals))
    co = U[:, 0] @ U[:, 1:]
    return {k: (r, df) for k, r in zip(keys, co) if abs(r) < 0.99999}


def run():
    pr = []
    diff = []
    for lin in focus:
        for key, (a,) in frameiter([lin]):
            for ty in types:
                for k, (r, df) in unit(a, ty).items():
                    pr.append(dict(**key, lin=lin, typ=ty, target=k, r=r, df=df))
    for lin, other in itertools.combinations(focus, 2):
        for key, (a, b) in frameiter([lin, other]):
            for ty in types:
                ia = unit(a, ty)
                ib = unit(b, ty)
                for k in sorted(set(ia) & set(ib)):
                    d = ia[k][0] - ib[k][0]
                    diff.append(dict(**key, lin=lin, other=other, typ=ty, target=k, delta=d))
    T = (
        pd.DataFrame(pr)
        .sort_values(["n", "df", "project", "tissue"], ascending=[False, False, True, True])
        .drop_duplicates(["lin", "typ", "target", "source"])
    )
    save(T, "lineage_source")
    D = (
        pd.DataFrame(diff)
        .sort_values(["n", "project", "tissue"], ascending=[False, True, True])
        .drop_duplicates(["lin", "other", "typ", "target", "source"])
    )
    save(D, "lineage_delta_source")

    def label(t, k):
        return cats.loc[k, "name"] if t == "Program" else k

    rows = []
    for (lin, t, k), q in T.groupby(["lin", "typ", "target"]):
        if len(q) < 5:
            continue
        r, lo, hi, p, tau = meta(q.r.values, q.df.values)
        rows.append(
            dict(
                lineage=lin,
                type=t,
                target=k,
                partner=label(t, k),
                sources=len(q),
                n=q.n.sum(),
                r=r,
                lo=lo,
                hi=hi,
                p=p,
            )
        )
    y = bh(pd.DataFrame(rows))
    save(y, "lineage_tests")
    for (lin, ty), g in y.groupby(["lineage", "type"]):
        t = g.query("q<.05 and r>0").sort_values("r", ascending=False)
        print(lin, ty, len(t), t.partner.iloc[:10].tolist(), flush=True)
    Q = (
        D.groupby(["lin", "other", "typ", "target"])
        .agg(m=("delta", "count"), n=("n", "sum"), delta=("delta", "mean"), se=("delta", "sem"))
        .reset_index()
        .query("m>=5")
    )
    Q["partner"] = [label(t, k) for t, k in zip(Q.typ, Q.target)]
    Q["p"] = 2 * st.t.sf(abs(Q.delta) / Q.se, Q.m - 1)
    w = st.t.ppf(0.975, Q.m - 1) * Q.se
    Q["lo"] = Q.delta - w
    Q["hi"] = Q.delta + w
    Y = bh(Q)
    save(Y, "lineage_deltas")
    print("deltas", len(Y), sum(Y.q < 0.05), Y.head(10).to_string(index=False))


if __name__ == "__main__":
    run()
